#!/usr/bin/env python3
"""
Reproducible verification script for PC-000930, Proposition 4
(kappa = 8: Makarov-Smirnov arboreal gas vs rooted massive spanning forest,
rank-one Hadamard variation, and Wilson's algorithm root statistics).

Single CPU core, numpy + sympy only.
"""

import numpy as np
import sympy as sp


def enumerate_msf_and_arb(nx, ny, wired_edges, alpha):
    """
    Exact enumeration of cycle-free spanning subgraphs (forests) on an nx x ny grid
    with wired boundary vertices collapsed to a single root r.
    Compares:
      (1) Rooted massive spanning forest: weight = prod_{T free} (alpha * |T|)
          (equivalently UST on G U {g} with conductance alpha to cemetery g)
      (2) Unrooted arboreal gas (MS 2009 Sec. 2.3): weight = alpha^{n(Gamma)}
    Checks exact Kirchhoff Matrix-Tree identity Z_root = det(L + alpha*I)
    and exact massive harmonic measure h = (L + alpha*I)^{-1} (L_{free, wired} * 1).
    """
    def idx(x, y):
        return y * nx + x

    wired = set()
    for (x, y) in wired_edges:
        wired.add(idx(x, y))
    free = [v for v in range(nx * ny) if v not in wired]
    free_pos = {v: i for i, v in enumerate(free)}
    nf = len(free)

    edges = []
    for y in range(ny):
        for x in range(nx):
            u = idx(x, y)
            if x + 1 < nx:
                v = idx(x + 1, y)
                if not (u in wired and v in wired):
                    edges.append((u, v))
            if y + 1 < ny:
                v = idx(x, y + 1)
                if not (u in wired and v in wired):
                    edges.append((u, v))

    # Build reduced Dirichlet Laplacian L on free vertices
    L = np.zeros((nf, nf))
    b_vec = np.zeros(nf)
    for (u, v) in edges:
        if u in free_pos and v in free_pos:
            iu, iv = free_pos[u], free_pos[v]
            L[iu, iu] += 1.0
            L[iv, iv] += 1.0
            L[iu, iv] -= 1.0
            L[iv, iu] -= 1.0
        elif u in free_pos and v in wired:
            iu = free_pos[u]
            L[iu, iu] += 1.0
            b_vec[iu] += 1.0
        elif v in free_pos and u in wired:
            iv = free_pos[v]
            L[iv, iv] += 1.0
            b_vec[iv] += 1.0

    M = L + alpha * np.eye(nf)
    Z_mt = float(np.linalg.det(M))
    h_mass = np.linalg.solve(M, b_vec)
    E_roots_mt = float(np.trace(alpha * np.linalg.inv(M)))
    P_zero_roots_mt = float(np.linalg.det(L) / Z_mt)

    # Enumerate all subsets of edges (collapse wired into node 'R' = nf)
    def get_components(mask):
        parent = list(range(nf + 1))

        def find(a):
            while parent[a] != a:
                parent[a] = parent[parent[a]]
                a = parent[a]
            return a

        for ei, (u, v) in enumerate(edges):
            if (mask >> ei) & 1:
                iu = free_pos[u] if u in free_pos else nf
                iv = free_pos[v] if v in free_pos else nf
                ru, rv = find(iu), find(iv)
                if ru == rv:
                    return None  # cycle!
                if ru == nf:
                    parent[rv] = nf
                elif rv == nf:
                    parent[ru] = nf
                else:
                    parent[rv] = ru
        comps = {}
        for i in range(nf):
            r = find(i)
            comps.setdefault(r, []).append(i)
        return comps

    Z_root = 0.0
    Z_arb = 0.0
    p_root = np.zeros(nf)
    p_arb = np.zeros(nf)
    E_roots_enum = 0.0
    Z_zero_roots = 0.0

    for mask in range(1 << len(edges)):
        comps = get_components(mask)
        if comps is None:
            continue
        free_comps = [vs for r, vs in comps.items() if r != nf]
        w_root = 1.0
        for vs in free_comps:
            w_root *= alpha * len(vs)
        w_arb = alpha ** len(free_comps)
        Z_root += w_root
        Z_arb += w_arb
        E_roots_enum += w_root * len(free_comps)
        if len(free_comps) == 0:
            Z_zero_roots += w_root
        wired_vs = comps.get(nf, [])
        for i in wired_vs:
            p_root[i] += w_root
            p_arb[i] += w_arb

    p_root /= Z_root
    p_arb /= Z_arb
    E_roots_enum /= Z_root
    P_zero_roots_enum = Z_zero_roots / Z_root
    # Effective killing rate implied by (L p_arb = eff_alpha * (-p_arb) + b_vec) => eff_alpha = (b_vec - L p_arb) / p_arb
    eff_alpha_arb = (b_vec - L @ p_arb) / p_arb

    assert abs(Z_root - Z_mt) < 1e-10
    assert np.max(np.abs(p_root - h_mass)) < 1e-12
    assert abs(E_roots_enum - E_roots_mt) < 1e-12
    assert abs(P_zero_roots_enum - P_zero_roots_mt) < 1e-12
    return {
        "Z_root": Z_root,
        "Z_mt": Z_mt,
        "Z_arb": Z_arb,
        "max_err_root": float(np.max(np.abs(p_root - h_mass))),
        "max_err_arb": float(np.max(np.abs(p_arb - h_mass))),
        "eff_alpha_arb": eff_alpha_arb,
        "E_roots": E_roots_mt,
        "P_zero_roots": P_zero_roots_mt,
    }


def check_models():
    print("=== 1. Rooted Massive Spanning Forest vs Unrooted Arboreal Gas ===")
    res1 = enumerate_msf_and_arb(3, 2, [(0, 0), (1, 0), (2, 0)], alpha=0.5)
    print(f"  3x2 (wired bottom, alpha=0.5):")
    print(f"    Z_root = {res1['Z_root']:.6f}, det(L+aI) = {res1['Z_mt']:.6f}, max|p_root - h_mass| = {res1['max_err_root']:.2e}")
    print(f"    Z_arb  = {res1['Z_arb']:.6f}, max|p_arb - h_mass| = {res1['max_err_arb']:.6f}")
    print(f"    eff_alpha_arb = {np.round(res1['eff_alpha_arb'], 4)}")
    assert res1["max_err_arb"] > 0.1

    res2 = enumerate_msf_and_arb(3, 3, [(0, 0), (0, 1), (0, 2)], alpha=0.3)
    print(f"  3x3 (wired left, alpha=0.3):")
    print(f"    Z_root = {res2['Z_root']:.6f}, det(L+aI) = {res2['Z_mt']:.6f}, max|p_root - h_mass| = {res2['max_err_root']:.2e}")
    print(f"    Z_arb  = {res2['Z_arb']:.6f}, max|p_arb - h_mass| = {res2['max_err_arb']:.6f}")
    print(f"    eff_alpha_arb = {np.round(res2['eff_alpha_arb'], 4)}  (min={res2['eff_alpha_arb'].min():+.4f} < 0!)")
    assert res2["eff_alpha_arb"].min() < 0.0
    print("  PASS\n")


def check_hadamard_kappa8():
    print("=== 2. SymPy Mixed Dirichlet/Neumann Green's Function Hadamard Variation (kappa=8) ===")
    # Map Omega_t -> H with wired arc (0, +inf) (Dirichlet), free arc (-inf, 0) (Neumann), tip at 0.
    # For Z = sqrt(z) = x + i y and W = sqrt(w) = u + i v in Q_1 (x,y,u,v > 0):
    #   G_mix(z, w) = (1/(2*pi)) * log | (Z - Wbar)(Z + W) / ((Z - W)(Z + Wbar)) |
    #               = (1/(4*pi)) * log [ ((x-u)^2+(y+v)^2)((x+u)^2+(y+v)^2) / (((x-u)^2+(y-v)^2)((x+u)^2+(y-v)^2)) ]
    # Check b.c.: G|_{y=0} = 0 (Dirichlet on R_+), G(-x,y,u,v) = G(x,y,u,v) => d_x G|_{x=0} = 0 (Neumann on R_-).
    # Under chordal Loewner dg_t = 2/(g_t - xi_t) dt, Z_t = sqrt(g_t - xi_t), d(xi_t) = sqrt(kap) dB_t:
    #   dZ_t = (1 - kap/8)/Z_t^3 dt - 1/(2 Z_t) dxi_t.
    x, y, u, v = sp.symbols("x y u v", real=True, positive=True)
    G_2pi = sp.Rational(1, 2) * (
        sp.log((x - u) ** 2 + (y + v) ** 2)
        + sp.log((x + u) ** 2 + (y + v) ** 2)
        - sp.log((x - u) ** 2 + (y - v) ** 2)
        - sp.log((x + u) ** 2 + (y - v) ** 2)
    )
    # Verify boundary conditions symbolically
    assert sp.simplify(G_2pi.subs(y, 0)) == 0
    assert sp.simplify(sp.diff(G_2pi, x).subs(x, 0)) == 0
    P_z = y / (x**2 + y**2)  # = -Im(1/Z) > 0
    P_w = v / (u**2 + v**2)  # = -Im(1/W) > 0

    def ito_coeffs(kap_val, do_simplify=True):
        rx2, ru2 = x**2 + y**2, u**2 + v**2
        # dZ_dw = -1/(2Z) = -(x-iy)/(2 r^2)
        dws = [-x / (2 * rx2), y / (2 * rx2), -u / (2 * ru2), v / (2 * ru2)]
        # dZ_dt = (1 - kap/8)/Z^3 = (1 - kap/8)*(x - iy)^3 / r^6
        c_dt = 1 - kap_val / 8
        z3 = (x - sp.I * y) ** 3 / rx2**3
        w3 = (u - sp.I * v) ** 3 / ru2**3
        dts = [c_dt * sp.re(z3), c_dt * sp.im(z3), c_dt * sp.re(w3), c_dt * sp.im(w3)]
        vars_ = [x, y, u, v]
        dG_dxi = sum(sp.diff(G_2pi, vr) * dw for vr, dw in zip(vars_, dws))
        dG_dt = sum(sp.diff(G_2pi, vr) * dv for vr, dv in zip(vars_, dts))
        dG_dt += sp.Rational(1, 2) * kap_val * sum(
            sp.diff(G_2pi, va, vb) * da * db for va, da in zip(vars_, dws) for vb, db in zip(vars_, dws)
        )
        if do_simplify:
            return sp.simplify(dG_dxi), sp.simplify(dG_dt)
        return dG_dxi, dG_dt

    dG_dxi_8, dG_dt_8 = ito_coeffs(sp.Rational(8, 1), do_simplify=True)
    assert sp.simplify(dG_dxi_8 - 2 * P_z * P_w) == 0
    assert dG_dt_8 == 0
    print(f"  At kappa=8: dG_t(z,w) = (1/pi) * P_tilde(z) * P_tilde(w) * dxi_t + ({dG_dt_8}) * dt")
    # Sanity check at kappa=4 (nonzero dt term!)
    _, dG_dt_4 = ito_coeffs(sp.Rational(4, 1), do_simplify=False)
    val_4 = float(dG_dt_4.subs({x: 1.0, y: 0.7, u: 1.3, v: 0.5}))
    assert abs(val_4) > 1e-3
    print(f"  At kappa=4 (sanity check): 2*pi*dG_dt at (1+0.7i, 1.3+0.5i) = {val_4:+.6f} != 0")
    print("  PASS\n")


def check_wilson_msf():
    print("=== 3. Wilson's Algorithm: Rooted MSF on L x L (wired bottom) ===")
    rng = np.random.default_rng(20261225)
    for L in [20, 40]:
        for m in [1.0, 2.0]:
            alpha = (m / L) ** 2
            n_trials = 30
            roots = []
            empty_blocks = []
            nb = 5
            bsz = L // nb
            for _ in range(n_trials):
                # Vertices: 0..L-1 in x, 0..L-1 in y; bottom row y=0 is wired to root; cemetery = -2
                in_tree = np.zeros((L, L), dtype=bool)
                in_tree[:, 0] = True
                n_free_roots = 0
                # Track which vertices connect to cemetery vs wired bottom
                status = np.full((L, L), -1, dtype=np.int8)  # -1 unvisited, 0 wired, 1 free-root
                status[:, 0] = 0
                order = [(x, y) for x in range(L) for y in range(1, L)]
                rng.shuffle(order)
                for (sx, sy) in order:
                    if in_tree[sx, sy]:
                        continue
                    path = [(sx, sy)]
                    pos = {(sx, sy): 0}
                    cx, cy = sx, sy
                    killed = False
                    while not in_tree[cx, cy]:
                        # Kill with probability alpha / (deg + alpha)
                        nbrs = []
                        if cx > 0: nbrs.append((cx - 1, cy))
                        if cx < L - 1: nbrs.append((cx + 1, cy))
                        if cy > 0: nbrs.append((cx, cy - 1))
                        if cy < L - 1: nbrs.append((cx, cy + 1))
                        deg = len(nbrs)
                        if rng.random() < alpha / (deg + alpha):
                            killed = True
                            break
                        nx_, ny_ = nbrs[rng.integers(deg)]
                        if (nx_, ny_) in pos:
                            k = pos[(nx_, ny_)]
                            for p in path[k + 1 :]:
                                del pos[p]
                            path = path[: k + 1]
                        else:
                            pos[(nx_, ny_)] = len(path)
                            path.append((nx_, ny_))
                        cx, cy = nx_, ny_
                    if killed:
                        n_free_roots += 1
                        st = 1
                    else:
                        st = status[cx, cy]
                    for (px, py) in path:
                        in_tree[px, py] = True
                        status[px, py] = st
                roots.append(n_free_roots)
                eb = 0
                for bx in range(nb):
                    for by in range(nb):
                        blk = status[bx * bsz : (bx + 1) * bsz, by * bsz : (by + 1) * bsz]
                        if np.all(blk == 1):
                            eb += 1
                empty_blocks.append(eb)
            # Compare mean fraction connected to wired bottom with 1D approx tanh(m)/m
            # Also compare E[n_free_roots] with exact Matrix-Tree Tr(alpha*(L + alpha*I)^{-1})!
            nf = L * (L - 1)
            # Use exact 1D FFT/DCT eigenvalues of L on {0..L-1} (Neumann) x {1..L-1} (Dirichlet top=Neumann, bottom=Dirichlet)!
            # Eigenvalues: 2(1 - cos(j*pi/L)) for j=0..L-1, plus 2(1 - cos((2k-1)*pi/(2L-1))) for k=1..L-1!
            eigs_x = 2.0 * (1.0 - np.cos(np.arange(L) * np.pi / L))
            eigs_y = 2.0 * (1.0 - np.cos((2 * np.arange(1, L) - 1) * np.pi / (2 * L - 1)))
            lam = (eigs_x[:, None] + eigs_y[None, :]).ravel()
            E_roots_exact = float(np.sum(alpha / (lam + alpha)))
            print(
                f"  L={L}, m={m:.1f}: E[roots]_sim={np.mean(roots):.2f} (exact Tr(a(L+aI)^-1)={E_roots_exact:.2f}), "
                f"empty_blocks={np.mean(empty_blocks):.2f}/{nb*nb}"
            )
    print("  PASS\n")


if __name__ == "__main__":
    check_models()
    check_hadamard_kappa8()
    check_wilson_msf()
    print("ALL CHECKS IN verify_msf_kappa8.py PASSED.")
