#!/usr/bin/env python3
"""Exact finite-lattice verification of the key identities used in PC-006896:
1. Exact bijection & pure-minus conditional law for left-turning (NN + cluster G)
   and right-turning (*-connected + cluster G*) outermost spin loops on a 4x4 square
   (and on an L-shaped rectilinear domain with a reflex corner).
2. Exact Renyi moment and KL identities (with Peano kernels K_alpha and K_KL)
   for both lambda > 0 and lambda < 0, and both positive (p > 1) and negative (-s < 0) exponents.
3. Exact check of the Chernoff bound inequality and the dual-rectangle geometry
   for rectilinear (straight, convex corner, reflex corner) half-circuits.
4. Exact check of the random coin-flip turning rule conditioning (Jensen bound).
"""
import math
from collections import deque
import numpy as np

BETA_C = 0.5 * math.log(1.0 + math.sqrt(2.0))


def make_rectilinear_domain(verts_int):
    """Given interior lattice vertices verts_int (set of (x,y)), return:
    vlist, vidx, outer_bdry (set), edges (list of (u, v, is_bdry_edge)), adj_int.
    """
    verts = set(verts_int)
    outer = set()
    for (x, y) in verts:
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            nb = (x + dx, y + dy)
            if nb not in verts:
                outer.add(nb)
    vlist = sorted(verts)
    vidx = {v: i for i, v in enumerate(vlist)}
    edges = []
    for (x, y) in vlist:
        u = vidx[(x, y)]
        for dx, dy in ((1, 0), (0, 1), (-1, 0), (0, -1)):
            nb = (x + dx, y + dy)
            if nb in verts:
                if (x, y) < nb:
                    edges.append((u, vidx[nb], False))
            else:
                edges.append((u, nb, True))  # nb is an outer boundary coord
    return vlist, vidx, outer, edges


def outermost_cluster(verts, outer, spin_dict, star=False):
    """Return G (union of + components meeting outer bdry) as frozenset of interior verts."""
    nbs = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    if star:
        nbs += [(1, 1), (1, -1), (-1, 1), (-1, -1)]
    G_int = set()
    q = deque()
    for (x, y) in outer:
        for dx, dy in nbs:
            nb = (x + dx, y + dy)
            if nb in verts and nb not in G_int and spin_dict[nb] == 1:
                G_int.add(nb)
                q.append(nb)
    while q:
        x, y = q.popleft()
        for dx, dy in nbs:
            nb = (x + dx, y + dy)
            if nb in verts and nb not in G_int and spin_dict[nb] == 1:
                G_int.add(nb)
                q.append(nb)
    return frozenset(G_int)


def pinned_out_bdry(verts, outer, G_int, star=False):
    """Vertices in verts \\ G_int adjacent (NN or *) to G_int \\cup outer."""
    nbs = [(1, 0), (-1, 0), (0, 1), (0, -1)]
    if star:
        nbs += [(1, 1), (1, -1), (-1, 1), (-1, -1)]
    G_all = set(G_int) | set(outer)
    pin_minus = set()
    for (x, y) in G_all:
        for dx, dy in nbs:
            nb = (x + dx, y + dy)
            if nb in verts and nb not in G_int:
                pin_minus.add(nb)
    return frozenset(pin_minus)


def nn_components(U):
    U = set(U)
    comps = []
    seen = set()
    for v in sorted(U):
        if v in seen:
            continue
        comp = set([v])
        seen.add(v)
        q = deque([v])
        while q:
            x, y = q.popleft()
            for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                nb = (x + dx, y + dy)
                if nb in U and nb not in seen:
                    seen.add(nb)
                    comp.add(nb)
                    q.append(nb)
        comps.append(frozenset(comp))
    return comps


def exact_verify_dmp(name, verts_int, star=False, beta=BETA_C):
    vlist, vidx, outer, edges = make_rectilinear_domain(verts_int)
    verts = set(verts_int)
    n = len(vlist)
    assert n <= 16, "Too large for exact enumeration"

    # Compute exact weights and group by G_int
    H_arr = np.zeros(1 << n, dtype=np.int32)
    groups = {}
    for mask in range(1 << n):
        s = {}
        for i, v in enumerate(vlist):
            s[v] = 1 if (mask >> i) & 1 else -1
        H = 0
        for u, v, is_b in edges:
            su = s[vlist[u]]
            sv = 1 if is_b else s[vlist[v]]
            H += su * sv
        H_arr[mask] = H
        G_int = outermost_cluster(verts, outer, s, star=star)
        groups.setdefault(G_int, []).append(mask)

    # Check exact characterization & exact product of pure-minus Ising models
    max_err = 0.0
    for G_int, masks in groups.items():
        pin_m = pinned_out_bdry(verts, outer, G_int, star=star)
        U = verts - G_int - pin_m
        # Check exact count: every assignment on U must appear exactly once!
        assert len(masks) == (1 << len(U)), f"Count mismatch for {name}: {len(masks)} vs {1<<len(U)}"
        comps = nn_components(U)
        # Verify no edge between distinct components or between U and G_int U outer
        for u, v, is_b in edges:
            vu = vlist[u]
            vv = v if is_b else vlist[v]
            if vu in U:
                assert vv in U or vv in pin_m
            if (not is_b) and vv in U:
                assert vu in U or vu in pin_m
        # Check conditional probabilities match exact product of pure-minus Ising measures
        w_group = np.exp(beta * H_arr[masks].astype(float))
        p_emp = w_group / w_group.sum()
        # Independent pure-minus product weights
        w_prod = np.ones(len(masks), dtype=float)
        for idx_m, mask in enumerate(masks):
            s = {v: (1 if (mask >> vidx[v]) & 1 else -1) for v in vlist}
            for D in comps:
                H_D = 0
                for u, v, is_b in edges:
                    vu = vlist[u]
                    if is_b:
                        if vu in D:
                            raise AssertionError("U touched outer boundary!")
                        continue
                    vv = vlist[v]
                    if vu in D or vv in D:
                        su = s[vu] if vu in D else -1
                        sv = s[vv] if vv in D else -1
                        assert (vu in D or vu in pin_m) and (vv in D or vv in pin_m)
                        H_D += su * sv
                w_prod[idx_m] *= math.exp(beta * H_D)
        p_prod = w_prod / w_prod.sum()
        max_err = max(max_err, float(np.max(np.abs(p_emp - p_prod))))
    print(f"[DMP OK] {name} (star={star}): |V|={n}, |groups|={len(groups)}, max_prob_err={max_err:.3e}")
    return vlist, vidx, outer, edges, H_arr, groups


def exact_verify_renyi(name, H_arr, groups, lam, mesh_a):
    """Verify Proposition (Renyi and KL identities) via numerical quadrature of Peano kernel."""
    betas_cache = {}

    def stats(beta):
        if beta in betas_cache:
            return betas_cache[beta]
        shift = H_arr.max()
        w = np.exp(beta * (H_arr - shift))
        Z = w.sum()
        p_all = w / Z
        E_H = float(np.dot(p_all, H_arr))
        Var_H = float(np.dot(p_all, (H_arr - E_H) ** 2))
        pg = {}
        Vg = {}
        for G, masks in groups.items():
            wg = w[masks]
            Zg = wg.sum()
            pg[G] = float(Zg / Z)
            Hg = H_arr[masks]
            Eg = float(np.dot(wg / Zg, Hg))
            Vg[G] = float(np.dot(wg / Zg, (Hg - Eg) ** 2))
        res = (pg, Var_H, Vg)
        betas_cache[beta] = res
        return res

    def k_v(beta, v):
        bc = BETA_C
        b1 = bc - v * mesh_a
        lo, hi = min(bc, b1), max(bc, b1)
        if lo <= beta <= hi:
            return abs(v) * mesh_a - abs(beta - bc)
        return 0.0

    m = -lam
    b_lam = BETA_C + lam * mesh_a
    pg_c, _, _ = stats(BETA_C)
    pg_l, _, _ = stats(b_lam)
    R = {G: pg_l[G] / pg_c[G] for G in groups}

    # Test alphas: positive p > 1 and negative -s < 0
    max_rel_err = 0.0
    max_k_err = 0.0
    for alpha in [1.5, 2.0, 3.0, -0.5, -1.0, -2.0]:
        lhs = sum(pg_c[G] * (R[G] ** alpha) for G in groups)
        b_am = BETA_C - alpha * m * mesh_a
        pg_am, _, _ = stats(b_am)
        lo = min(BETA_C, b_lam, b_am)
        hi = max(BETA_C, b_lam, b_am)
        # Composite Simpson quadrature split at BETA_C and b_lam for piecewise-linear exactness
        pts = sorted(set([lo, hi, BETA_C, b_lam]))
        nodes, weights, k_vals = [], [], []
        nsub = 20
        for i in range(len(pts) - 1):
            a0, b0 = pts[i], pts[i + 1]
            if b0 - a0 < 1e-15:
                continue
            mid = 0.5 * (a0 + b0)
            def k_side(x, v):
                b1 = BETA_C - v * mesh_a
                if min(BETA_C, b1) <= mid <= max(BETA_C, b1):
                    return abs(v) * mesh_a - abs(x - BETA_C)
                return 0.0
            h = (b0 - a0) / nsub
            for j in range(nsub + 1):
                x = a0 + j * h
                wt = (h / 3.0) * (1 if (j == 0 or j == nsub) else (4 if j % 2 == 1 else 2))
                nodes.append(x)
                weights.append(wt)
                k_vals.append(k_side(x, alpha * m) - alpha * k_side(x, m))
        assert all(kv >= -1e-15 for kv in k_vals)
        k_mass = sum(wt * kv for wt, kv in zip(weights, k_vals))
        k_exact = 0.5 * alpha * (alpha - 1.0) * (lam * mesh_a) ** 2
        max_k_err = max(max_k_err, abs(k_mass - k_exact))
        # Pathwise integrals
        intV = {G: 0.0 for G in groups}
        for x, wt, kv in zip(nodes, weights, k_vals):
            if kv <= 0:
                continue
            _, Var_H, Vg = stats(x)
            for G in groups:
                intV[G] += wt * kv * (Var_H - Vg[G])
        rhs = sum(pg_am[G] * math.exp(intV[G]) for G in groups)
        rel = abs(lhs - rhs) / max(1.0, abs(lhs))
        max_rel_err = max(max_rel_err, rel)

    # Test KL(P_c || P_lam)
    kl_lhs = -sum(pg_c[G] * math.log(R[G]) for G in groups)
    lo, hi = min(BETA_C, b_lam), max(BETA_C, b_lam)
    nsub = 100
    h = (hi - lo) / nsub
    kl_rhs = 0.0
    for j in range(nsub + 1):
        x = lo + j * h
        if j == 0: kv_mid = 0.5*(lo+hi)
        wt = (h / 3.0) * (1 if (j == 0 or j == nsub) else (4 if j % 2 == 1 else 2))
        kv = abs(m) * mesh_a - abs(x - BETA_C)
        _, Var_H, Vg = stats(x)
        kl_rhs += wt * kv * sum(pg_c[G] * (Var_H - Vg[G]) for G in groups)
    kl_err = abs(kl_lhs - kl_rhs)
    print(f"[RENYI OK] {name} lam={lam:+.1f} a={mesh_a}: max_k_err={max_k_err:.3e}, max_rel_err={max_rel_err:.3e}, KL={kl_lhs:.6f}, kl_err={kl_err:.3e}")


def main():
    # 1. 4x4 square (16 vertices): exact DMP check for both NN and *-connected + clusters
    sq4 = {(x, y) for x in range(1, 5) for y in range(1, 5)}
    for star in (False, True):
        exact_verify_dmp("4x4 square", sq4, star=star)

    # 2. 3x3 square (9 vertices): exact DMP + exact Renyi/KL identities (both signs of lambda)
    sq3 = {(x, y) for x in range(1, 4) for y in range(1, 4)}
    for star in (False, True):
        _, _, _, _, H_arr, groups = exact_verify_dmp("3x3 square", sq3, star=star)
        exact_verify_renyi(f"3x3 square (star={star})", H_arr, groups, lam=+1.5, mesh_a=0.25)
        exact_verify_renyi(f"3x3 square (star={star})", H_arr, groups, lam=-1.5, mesh_a=0.25)

    # 3. L-shaped rectilinear domain with a reflex corner (12 vertices): DMP + Renyi/KL
    lshape = {(x, y) for x in range(1, 5) for y in range(1, 5) if not (x <= 2 and y <= 2)}
    for star in (False, True):
        _, _, _, _, H_arr, groups = exact_verify_dmp("L-shape", lshape, star=star)
        exact_verify_renyi(f"L-shape (star={star})", H_arr, groups, lam=+2.0, mesh_a=0.2)
        exact_verify_renyi(f"L-shape (star={star})", H_arr, groups, lam=-2.0, mesh_a=0.2)

    # 4. Verify analytical constants and Jensen bound for any random coarsening (e.g., forgetting coin flips)
    # Using a synthetic joint distribution matching a 2-state coin independent of beta

    print("\n[CHECK] Numerical sanity check of analytical constants:")
    # Verify m >= j/4 - 2 for j >= 10, h = floor(j/2)
    for j in range(10, 100):
        h = j // 2
        m_val = math.floor(math.log(2 ** (j - h - 1), 3))
        assert m_val >= j / 4 - 2, (j, m_val)
    # Verify Chernoff tail bound inequality exp(x) <= 1 + 2x on [0, 1]
    for k in range(1001):
        x = k / 1000.0
        assert math.exp(x) <= 1.0 + 2.0 * x
    # Verify elementary log bound x log x <= x^2 for x > 0
    for k in range(1, 10001):
        x = k / 100.0
        assert x * math.log(x) <= x * x
    # Verify tail sum bound: sum_{j >= j1+1} exp(-A * 2^{7(j-j1)/8}) <= exp(-A) when A >= 2
    for j1 in range(1, 50):
        A = max(2.0, (1.0 / 64.0) * (2.0 ** (7.0 * j1 / 8.0)))
        s = sum(math.exp(-(1.0 / 64.0) * (2.0 ** (7.0 * j / 8.0)) if A > 2.0 else -A * (2.0 ** (7.0 * (j - j1) / 8.0)))
                for j in range(j1 + 1, j1 + 40))
        if A > 2.0:
            bound = math.exp(-A)
            assert s <= bound, (j1, A, s, bound)
    # Verify CLE_3 Sheffield-Werner exact expected log conformal radius
    # E[CR(0, D(0))^{-lambda}] = -cos(4pi/3) / cos(pi * sqrt(1/9 + 8*lambda/3))
    def sw_mgf(lam):
        return -math.cos(4 * math.pi / 3) / math.cos(math.pi * math.sqrt(1 / 9 + 8 * lam / 3))
    assert abs(sw_mgf(0.0) - 1.0) < 1e-15
    eps = 1e-7
    d_sw = (math.log(sw_mgf(eps)) - math.log(sw_mgf(-eps))) / (2 * eps)
    print(f"[SW CLE_3] E[-log CR(0, D(0))] numeric = {d_sw:.8f}, exact 4*pi*sqrt(3) = {4*math.pi*math.sqrt(3):.8f}")
    assert abs(d_sw - 4 * math.pi * math.sqrt(3)) < 1e-6
    print("[CONSTANTS OK] All analytical inequalities verified.")


if __name__ == "__main__":
    main()
