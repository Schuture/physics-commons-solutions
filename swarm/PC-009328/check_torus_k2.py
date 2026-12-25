import numpy as np
import sys; import os; _HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, _HERE)
from vr_gaps import build_vr_complex, gaps_hodge

def torus_k2_mode0(L, ri, rj, metric="linf"):
    assert rj < L / 3.0
    # Build all offset-cliques of size 2 (triangles containing 0), 3 (tetrahedra containing 0)
    # normalized so min vertex under lexicographic order is 0!
    def in_r(dx, dy, r):
        if dx == 0 and dy == 0: return False
        d = max(abs(dx), abs(dy)) if metric == "linf" else np.hypot(dx, dy)
        return d <= r + 1e-12
    # Since rj < L/3, we can work directly in Z^2 without ANY wrap-around!
    pts_r = [(dx, dy) for dx in range(-int(rj), int(rj)+1) for dy in range(-int(rj), int(rj)+1) if in_r(dx, dy, rj)]
    # Canonical triangle orbit: 3 vertices {v0, v1, v2} in Z^2 translated so min lex vertex is (0,0)
    def canon_simplex(vs):
        s = min(vs)
        return tuple(sorted([(v[0]-s[0], v[1]-s[1]) for v in vs]))
    def ok_simplex(vs, r):
        for a in range(len(vs)):
            for b in range(a+1, len(vs)):
                if not in_r(vs[a][0]-vs[b][0], vs[a][1]-vs[b][1], r):
                    return False
        return True
    # Enumerate canonical triangles containing (0,0) as min vertex
    pos_pts = [p for p in pts_r if p > (0, 0)]
    tris_j = []
    tris_i = []
    for a_i, p1 in enumerate(pos_pts):
        for p2 in pos_pts[a_i+1:]:
            if in_r(p2[0]-p1[0], p2[1]-p1[1], rj):
                tris_j.append(((0,0), p1, p2))
                if in_r(p1[0], p1[1], ri) and in_r(p2[0], p2[1], ri) and in_r(p2[0]-p1[0], p2[1]-p1[1], ri):
                    tris_i.append(((0,0), p1, p2))
    idx_tj = {t: i for i, t in enumerate(tris_j)}
    i_in_j = [idx_tj[t] for t in tris_i]
    # Enumerate canonical edges containing (0,0) as min vertex
    edges_i = [((0,0), p) for p in pos_pts if in_r(p[0], p[1], ri)]
    idx_ei = {e: i for i, e in enumerate(edges_i)}
    # d2^i in mode 0
    D2i = np.zeros((len(edges_i), len(tris_i)), float)
    for j, (p0, p1, p2) in enumerate(tris_i):
        for sgn, f in [(1.0, (p1, p2)), (-1.0, (p0, p2)), (1.0, (p0, p1))]:
            cf = canon_simplex(f)
            D2i[idx_ei[cf], j] += sgn
    # Enumerate canonical tetrahedra containing (0,0) as min vertex
    tets_j = []
    for t in tris_j:
        p0, p1, p2 = t
        for p3 in pos_pts:
            if p3 <= p2: continue
            if in_r(p3[0]-p1[0], p3[1]-p1[1], rj) and in_r(p3[0]-p2[0], p3[1]-p2[1], rj):
                tets_j.append((p0, p1, p2, p3))
    D3j = np.zeros((len(tris_j), len(tets_j)), float)
    for j, tet in enumerate(tets_j):
        for pos in range(4):
            sgn = 1.0 if pos % 2 == 0 else -1.0
            face = tet[:pos] + tet[pos+1:]
            cf = canon_simplex(face)
            D3j[idx_tj[cf], j] += sgn
    # Also construct the canonical 2-form area vector: signed area det(p1, p2)!
    # Check it is in ker(D2j^T) and ker(D3j^T)!
    area_j = np.array([float(p1[0]*p2[1] - p1[1]*p2[0]) for (p0, p1, p2) in tris_j])
    area_i = area_j[i_in_j]
    # Check D3j.T @ area_j == 0!
    assert np.linalg.norm(D3j.T @ area_j) < 1e-10
    # Compute rank of D2j (to verify dim H_2(m=0) == 1!)
    edges_j = [((0,0), p) for p in pos_pts]
    idx_ej = {e: i for i, e in enumerate(edges_j)}
    D2j = np.zeros((len(edges_j), len(tris_j)), float)
    for j, (p0, p1, p2) in enumerate(tris_j):
        for sgn, f in [(1.0, (p1, p2)), (-1.0, (p0, p2)), (1.0, (p0, p1))]:
            D2j[idx_ej[canon_simplex(f)], j] += sgn
    r2j = np.linalg.matrix_rank(D2j, tol=1e-9)
    r3j = np.linalg.matrix_rank(D3j, tol=1e-9)
    b2_0 = len(tris_j) - r2j - r3j
    # Compute G = ||P_{Z_0} h_0||^2 where h_0 = area_j / ||area_j|| (wait: verify area_j is orthogonal to im(D2j^T)!)
    # Actually compute exact ker(D2j) and ker(D3j^T) via SVD!
    U2, s2, Vt2 = np.linalg.svd(D2j, full_matrices=True)
    # Delta_2 = D2j.T @ D2j + D3j @ D3j.T
    Del2 = D2j.T @ D2j + D3j @ D3j.T
    ev, ec = np.linalg.eigh(Del2)
    sc = max(1.0, ev[-1])
    h0 = ec[:, ev <= 1e-11 * sc]
    # Z0 = ker(D2i) zero-extended
    _, s2i, Vt2i = np.linalg.svd(D2i, full_matrices=True)
    r2i = int(np.sum(s2i > 1e-9))
    Z0i = Vt2i[r2i:].T
    Z0 = np.zeros((len(tris_j), Z0i.shape[1]))
    Z0[i_in_j, :] = Z0i
    G = (Z0.T @ h0).T @ (Z0.T @ h0)
    ge = np.linalg.eigvalsh(G)
    # Check if area_j equals h0 (up to scaling)!
    if h0.shape[1] == 1:
        cos_area = abs(float((area_j / np.linalg.norm(area_j)) @ h0[:, 0]))
        ratio_area_sq = float(np.sum(area_i**2) / np.sum(area_j**2))
    else:
        cos_area = np.nan; ratio_area_sq = np.nan
    # Closed-form sum of (x1 y2 - y1 x2)^2 over canonical triangles in [-r, r]^2!
    S_area = float(np.sum(area_j**2))
    lpp_0 = 1.0 - np.sqrt(1.0 - ge.min()) if (len(ge) and 1e-9 < ge.min() < 1 - 1e-9) else 1.0
    return {
        "n_t2i": len(tris_i), "n_t2j": len(tris_j), "n_t3j": len(tets_j),
        "b2_m0": b2_0, "h0_evals": ge.tolist(), "lpp_m0": lpp_0,
        "cos_area": cos_area, "ratio_area_sq": ratio_area_sq, "S_area": S_area,
        "S_area_over_r8": S_area / (rj ** 8),
    }

print("=== T^2 grid (linf) k=2 mode (0,0) EXACT area-form scaling test! ===")
for rj in [1, 2, 3, 4]:
    res = torus_k2_mode0(100, 1, rj, "linf")
    print(f"  ri=1 rj={rj}: |t2j|={res['n_t2j']:4d} |t3j|={res['n_t3j']:5d} b2_0={res['b2_m0']} cos_area={res['cos_area']:.6f} h0_ev={res['h0_evals'][0]:.6e} area_ratio={res['ratio_area_sq']:.6e} lpp_0={res['lpp_m0']:.6e} S_area/r^8={res['S_area_over_r8']:.4f}")
