#!/usr/bin/env python3
"""
Exact 3D infinitesimal rigidity-matrix rank decomposition, Lees-Edwards
shear-blocking test, body-twist null-space rigid-cluster partition, and
unilateral Coulomb force-admissibility LP for sphere contact networks.

All arrays use float64. Rotations are scaled by mean radius a_bar:
    w_i = a_bar * theta_i
and effective contact lever arms satisfy ell_i + ell_j = d_ij exactly
(ell_i = a_i * d_ij / (a_i + a_j)), so global rigid-body motions lie in
ker(R) to machine precision even for finite overlaps delta_ij > 0.
"""
import numpy as np
import scipy.linalg as la
import scipy.sparse as sp
from scipy.optimize import linprog


def tangent_basis(n):
    """Return orthonormal vectors (t1, t2) such that (t1, t2, n) is right-handed."""
    ax = np.argmin(np.abs(n))
    e = np.zeros(3)
    e[ax] = 1.0
    t1 = np.cross(n, e)
    t1 /= np.linalg.norm(t1)
    t2 = np.cross(n, t1)
    t2 /= np.linalg.norm(t2)
    return t1, t2


class UnionFind:
    def __init__(self, n):
        self.p = list(range(n))
        self.sz = [1] * n

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return False
        if self.sz[ra] < self.sz[rb]:
            ra, rb = rb, ra
        self.p[rb] = ra
        self.sz[ra] += self.sz[rb]
        return True


def _contact_rows_spec(state, mode):
    """Return number of constraint rows (0, 1, 2, or 3) for a contact state.
    state: 1=frictionless, 2=sticking frictional, 3=sliding frictional.
    """
    if mode == "frictional_true":
        if state == 2:
            return 3
        if state == 3:
            return 1
        return 0
    elif mode == "frictional_all_stick":
        return 3 if state in (2, 3) else 0
    elif mode == "frictional_conn":
        return 1 if state in (2, 3) else 0
    elif mode == "frictional_slip_perp":
        if state == 2:
            return 3
        if state == 3:
            return 2
        return 0
    elif mode == "all_true":
        return 3 if state == 2 else 1
    elif mode == "all_stick":
        return 3
    elif mode == "all_conn":
        return 1
    elif mode == "stick_only":
        return 3 if state == 2 else 0
    else:
        raise ValueError(f"Unknown mode: {mode}")


def prepare_contacts(pos, radii, L, gamma, contacts, mode="frictional_true",
                     slip_dirs=None, open_bc=None):
    """Filter contacts and compute exact geometry.
    contacts: (Nc, 6) array of [i, j, mx, my, mz, state] where
        r_ij = pos[j] - pos[i] + [L*mx + gamma*L*my, L*my, L*mz].
    open_bc: None (periodic), 'all' (drop any wrapping edge), or 'y' (drop my!=0).
    """
    a_bar = float(np.mean(radii))
    edges = []
    for idx, c in enumerate(contacts):
        i, j, mx, my, mz, st = int(c[0]), int(c[1]), int(c[2]), int(c[3]), int(c[4]), int(c[5])
        if i == j and mx == 0 and my == 0 and mz == 0:
            continue
        if open_bc == "all" and (mx != 0 or my != 0 or mz != 0):
            continue
        if open_bc == "y" and my != 0:
            continue
        nrows = _contact_rows_spec(st, mode)
        if nrows == 0:
            continue
        shift = np.array([L * mx + gamma * L * my, L * my, L * mz], dtype=np.float64)
        rij = pos[j] - pos[i] + shift
        dij = float(np.linalg.norm(rij))
        if dij <= 0.0:
            continue
        n = rij / dij
        ell_i = radii[i] * dij / (radii[i] + radii[j])
        ell_j = radii[j] * dij / (radii[i] + radii[j])
        if mode == "frictional_slip_perp" and st == 3 and slip_dirs is not None:
            sd = np.asarray(slip_dirs[idx], dtype=np.float64)
            sd = sd - np.dot(sd, n) * n
            nsd = np.linalg.norm(sd)
            if nsd > 1e-12:
                t1 = sd / nsd
                t2 = np.cross(n, t1)
                t2 /= np.linalg.norm(t2)
                # Use t2 (perpendicular to slip direction) as the 2nd row
                t1, t2 = t2, t1
            else:
                t1, t2 = tangent_basis(n)
        else:
            t1, t2 = tangent_basis(n)
        edges.append({
            "i": i, "j": j, "m": (mx, my, mz), "shift": shift,
            "state": st, "nrows": nrows, "dij": dij,
            "n": n, "t1": t1, "t2": t2,
            "ell_i": ell_i, "ell_j": ell_j, "orig_idx": idx,
        })
    return edges, a_bar


def build_rigidity_matrix(edges, active_nodes, node_to_local, a_bar, L,
                          include_rot=True, normalize_rows=True):
    """Build dense or sparse rigidity matrix R and shear-coupling column c_gamma.
    DOF per active particle: (ux, uy, uz, wx, wy, wz) if include_rot else (ux, uy, uz).
    Returns (rows, cols, data, row_slice_per_edge, M, D, c_gamma).
    """
    dof = 6 if include_rot else 3
    D = dof * len(active_nodes)
    rr, cc, dd = [], [], []
    c_gamma_list = []
    edge_row_ranges = []
    row = 0

    def add_row(i_loc, j_loc, vec_u, rot_i, rot_j, my):
        nonlocal row
        entries = []
        for k in range(3):
            if vec_u[k] != 0.0:
                entries.append((dof * i_loc + k, -vec_u[k]))
                entries.append((dof * j_loc + k,  vec_u[k]))
        if include_rot and (rot_i is not None):
            for k in range(3):
                if rot_i[k] != 0.0:
                    entries.append((dof * i_loc + 3 + k, rot_i[k]))
                if rot_j[k] != 0.0:
                    entries.append((dof * j_loc + 3 + k, rot_j[k]))
        cg = (L * my) * vec_u[0]
        if normalize_rows:
            rn = float(np.sqrt(sum(v * v for _, v in entries)))
            if rn > 0.0:
                inv_rn = 1.0 / rn
                entries = [(col, v * inv_rn) for col, v in entries]
                cg *= inv_rn
        for col, v in entries:
            rr.append(row)
            cc.append(col)
            dd.append(v)
        c_gamma_list.append(cg)
        row += 1

    for e in edges:
        li = node_to_local[e["i"]]
        lj = node_to_local[e["j"]]
        n, t1, t2 = e["n"], e["t1"], e["t2"]
        my = e["m"][1]
        r0 = row
        # Normal row: n . (u_j - u_i) = 0
        add_row(li, lj, n, None, None, my)
        if e["nrows"] >= 2:
            # Tangential row 1: t1 . (u_j - u_i) - (ell_i/a_bar)(n x t1).w_i - (ell_j/a_bar)(n x t1).w_j = 0
            nxt1 = np.cross(n, t1)
            add_row(li, lj, t1, -(e["ell_i"] / a_bar) * nxt1, -(e["ell_j"] / a_bar) * nxt1, my)
        if e["nrows"] >= 3:
            nxt2 = np.cross(n, t2)
            add_row(li, lj, t2, -(e["ell_i"] / a_bar) * nxt2, -(e["ell_j"] / a_bar) * nxt2, my)
        edge_row_ranges.append((r0, row))

    M = row
    c_gamma = np.array(c_gamma_list, dtype=np.float64)
    R = sp.coo_matrix((dd, (rr, cc)), shape=(M, D)).tocsr()
    return R, c_gamma, edge_row_ranges


def _lattice_wrap_info(cluster_nodes, rigid_edges):
    """Compute wrapping dimension and axes (x, y, z) of a rigid-edge cluster."""
    adj = {u: [] for u in cluster_nodes}
    for e in rigid_edges:
        u, v, m = e["i"], e["j"], e["m"]
        adj[u].append((v, m))
        adj[v].append((u, (-m[0], -m[1], -m[2])))
    root = cluster_nodes[0]
    visited = {root: (0, 0, 0)}
    stack = [root]
    cycles = []
    while stack:
        u = stack.pop()
        mu = visited[u]
        for v, m_uv in adj[u]:
            mv = (mu[0] + m_uv[0], mu[1] + m_uv[1], mu[2] + m_uv[2])
            if v not in visited:
                visited[v] = mv
                stack.append(v)
            else:
                c = (mv[0] - visited[v][0], mv[1] - visited[v][1], mv[2] - visited[v][2])
                if c != (0, 0, 0):
                    cycles.append(c)
    if not cycles:
        return 0, (False, False, False), np.zeros((0, 3), dtype=int)
    Cmat = np.unique(np.array(cycles, dtype=float), axis=0)
    rank = int(np.linalg.matrix_rank(Cmat, tol=1e-9))
    wraps_x = bool(np.any(np.abs(Cmat[:, 0]) > 0))
    wraps_y = bool(np.any(np.abs(Cmat[:, 1]) > 0))
    wraps_z = bool(np.any(np.abs(Cmat[:, 2]) > 0))
    # True 2D span of the flow-gradient (x, y) plane requires rank 2 in (mx, my)
    # Note: a 1D diagonal cycle (1,1,0) already resists simple shear by stretching!
    return rank, (wraps_x, wraps_y, wraps_z), Cmat.astype(int)


def _check_shear_block_from_svd(U, s, r, c_gamma, tol_shear=1e-7):
    """Check whether c_gamma has a nonzero component orthogonal to col(R)."""
    cnorm = float(np.linalg.norm(c_gamma))
    if cnorm == 0.0:
        return False, 0.0
    proj = U[:, :r].T @ c_gamma
    perp = c_gamma - U[:, :r] @ proj
    rel_perp = float(np.linalg.norm(perp)) / cnorm
    return (rel_perp > tol_shear), rel_perp


def analyze_rigidity(pos, radii, L, gamma, contacts, mode="frictional_true",
                     tau=1e-8, tau_list=None, eps_rig=1e-6, slip_dirs=None,
                     open_bc=None, include_rot=None, test_nonadj=False,
                     test_cluster_shear=True, max_dense_dim=7000):
    """Full exact 3D rigidity-matrix rank & rigid-cluster decomposition.

    Returns a dict with:
      - N_a, D, M, C_net, C_ind, redundancy, N0, Nss
      - rank_by_tau: dict tau -> (r, C_ind, N0)
      - shear_blocked (global), shear_rel_perp
      - rigid_clusters: list of dicts sorted by size desc (size >= 2)
      - f_rig, s_max, s_max_frac, spans_x, spans_y, spans_z, spans_xy, spans_xyz,
        has_shear_blocking_cluster, max_edge_rig_gap, singular_value_gaps
    """
    N = len(pos)
    if include_rot is None:
        include_rot = (mode != "all_conn" and mode != "frictional_conn")
    dof = 6 if include_rot else 3

    edges, a_bar = prepare_contacts(pos, radii, L, gamma, contacts, mode=mode,
                                    slip_dirs=slip_dirs, open_bc=open_bc)
    if tau_list is None:
        tau_list = [1e-11, 1e-10, 1e-9, 1e-8, 1e-7, 1e-6, 1e-5]

    if len(edges) == 0:
        return {
            "mode": mode, "open_bc": open_bc, "include_rot": include_rot,
            "N": N, "N_a": 0, "N_c": 0, "D": 0, "M": 0,
            "Z": 0.0, "C_net": 0.0, "C_ind": 0.0, "redundancy": 0.0,
            "rank": 0, "N0": 0, "Nss": 0,
            "rank_by_tau": {t: (0, 0.0, 0) for t in tau_list},
            "shear_blocked": False, "shear_rel_perp": 0.0,
            "clusters": [], "f_rig": 0.0, "f_rig_all": 0.0,
            "s_max": 0, "s_max_frac": 0.0,
            "spans_x": False, "spans_y": False, "spans_z": False,
            "spans_xy": False, "spans_xyz": False, "max_wrap_dim": 0,
            "has_shear_blocking_cluster": False, "max_sb_cluster_size": 0,
            "min_edge_nonrig": None, "max_edge_rig": None,
            "sv_gap_at_tau": None,
        }

    # Find active nodes and connected components of the active contact graph
    active_set = sorted({e["i"] for e in edges} | {e["j"] for e in edges})
    N_a = len(active_set)
    g2l = {g: l for l, g in enumerate(active_set)}
    uf_cc = UnionFind(N_a)
    for e in edges:
        uf_cc.union(g2l[e["i"]], g2l[e["j"]])

    cc_nodes = {}
    for l, g in enumerate(active_set):
        cc_nodes.setdefault(uf_cc.find(l), []).append(g)
    cc_edges = {root: [] for root in cc_nodes}
    for e in edges:
        cc_edges[uf_cc.find(g2l[e["i"]])].append(e)

    total_M = sum(e["nrows"] for e in edges)
    total_D = dof * N_a
    total_rank = 0
    rank_by_tau = {t: 0 for t in tau_list}
    global_shear_blocked = False
    global_shear_rel_perp = 0.0
    max_edge_rig = 0.0
    min_edge_nonrig = np.inf
    sv_gaps = []

    uf_rig = UnionFind(N_a)
    rigid_edges_all = []
    # Also store per-component null space info for optional non-adjacent pair check
    nonadj_extra_merges = []

    for root, nodes in cc_nodes.items():
        cedges = cc_edges[root]
        nc = len(nodes)
        n2l = {g: idx for idx, g in enumerate(nodes)}
        R_sp, c_gam, _ = build_rigidity_matrix(
            cedges, nodes, n2l, a_bar, L, include_rot=include_rot, normalize_rows=True
        )
        Mc, Dc = R_sp.shape
        if max(Mc, Dc) > max_dense_dim:
            raise RuntimeError(f"Component too large for dense SVD: {Mc}x{Dc}")

        # Full_matrices=True on Vh needed for null space V0
        R_den = R_sp.toarray()
        U, s, Vt = la.svd(R_den, full_matrices=True)
        s0 = float(s[0]) if len(s) > 0 else 0.0
        for t in tau_list:
            rank_by_tau[t] += int(np.sum(s > t * s0)) if s0 > 0 else 0
        thr = max(tau * s0, 100.0 * max(Mc, Dc) * np.finfo(float).eps * s0) if s0 > 0 else 0.0
        # Actually honor explicit tau directly so tau sensitivity sweep is transparent
        r = int(np.sum(s > tau * s0)) if s0 > 0 else 0
        total_rank += r
        if 0 < r < len(s) and s[r] > 0:
            sv_gaps.append(float(s[r - 1] / s[r]))
        elif r == len(s) and r > 0:
            sv_gaps.append(float("inf"))

        sb, relp = _check_shear_block_from_svd(U, s, r, c_gam, tol_shear=max(10.0 * tau, 1e-7))
        if sb:
            global_shear_blocked = True
        if relp > global_shear_rel_perp:
            global_shear_rel_perp = relp

        # Null space V0: shape (Dc, N0c)
        V0 = Vt[r:, :].T
        N0c = Dc - r

        # Test every contact edge in this component for mutual infinitesimal rigidity
        # (Exact, basis-invariant Frobenius norm over all orthonormal basis vectors of ker(R))
        if N0c == 0:
            # Fully locked to fixed cell: every edge in component is rigid!
            for e in cedges:
                uf_rig.union(g2l[e["i"]], g2l[e["j"]])
                rigid_edges_all.append(e)
        else:
            for e in cedges:
                li, lj = n2l[e["i"]], n2l[e["j"]]
                du = V0[dof * lj:dof * lj + 3, :] - V0[dof * li:dof * li + 3, :]
                if include_rot:
                    wi = V0[dof * li + 3:dof * li + 6, :]
                    wj = V0[dof * lj + 3:dof * lj + 6, :]
                    dw = wj - wi
                    # Relative velocity at contact point: du - (1/a_bar)*(ell_i*wi + ell_j*wj) x n
                    wsum = (e["ell_i"] * wi + e["ell_j"] * wj) / a_bar
                    # cross(wsum, n) column-wise
                    n = e["n"]
                    dv = du - np.cross(wsum.T, n).T
                    # Basis-invariant Frobenius norm of [dw; dv]
                    # Also check max relative to particle motion scale for clean gap
                    delta = float(np.sqrt(np.sum(dw * dw) + np.sum(dv * dv)))
                else:
                    # Frictionless spheres: edge rigid iff longitudinal AND transverse
                    # center displacements match? No, for a single pair of point particles
                    # with no rotation, two points keep distance iff n.du = 0 (always true!).
                    # For a rigid body in 3D, a pair of points can rotate around midpoint,
                    # so only non-collinear >= 4-particle bodies lock all 3 translations.
                    # Here we test distance preservation; wait: for central-force connectivity
                    # of a body with no rotation, testing dw is N/A, so mark pair rigid if du=0
                    # (fixed-cell) OR use pairwise distance constancy in null space (below).
                    delta = float(np.sqrt(np.sum(du * du)))

                if delta < eps_rig:
                    if delta > max_edge_rig:
                        max_edge_rig = delta
                    uf_rig.union(g2l[e["i"]], g2l[e["j"]])
                    rigid_edges_all.append(e)
                else:
                    if delta < min_edge_nonrig:
                        min_edge_nonrig = delta

            # Optional exact check for non-adjacent mutually rigid particles (open_bc='all')
            if test_nonadj and include_rot and open_bc == "all" and nc >= 3 and N0c > 6:
                rng = np.random.default_rng(12345)
                k_proj = min(N0c, 8)
                G = rng.standard_normal((N0c, k_proj))
                Q = V0 @ G  # (Dc, k_proj)
                twists = np.zeros((nc, 6 * k_proj), dtype=np.float64)
                for idx_loc, g in enumerate(nodes):
                    rg = pos[g]
                    u_m = Q[dof * idx_loc:dof * idx_loc + 3, :]
                    th_m = Q[dof * idx_loc + 3:dof * idx_loc + 6, :] / a_bar
                    v0_m = u_m - np.cross(th_m.T, rg).T
                    twists[idx_loc, :3 * k_proj] = (th_m * a_bar).ravel()
                    twists[idx_loc, 3 * k_proj:] = v0_m.ravel()
                # Check pairs with close random twist projections, verify exactly on full V0
                # Use simple squared distance via Gram/norms (fast for nc <= 2000)
                t_norm2 = np.sum(twists * twists, axis=1)
                d2 = t_norm2[:, None] + t_norm2[None, :] - 2.0 * (twists @ twists.T)
                cand_i, cand_j = np.where(np.triu(d2 < (100.0 * eps_rig * k_proj) ** 2, k=1))
                for a_l, b_l in zip(cand_i, cand_j):
                    ga, gb = nodes[a_l], nodes[b_l]
                    if uf_rig.find(g2l[ga]) == uf_rig.find(g2l[gb]):
                        continue
                    wa = V0[dof * a_l + 3:dof * a_l + 6, :]
                    wb = V0[dof * b_l + 3:dof * b_l + 6, :]
                    dw = wb - wa
                    rab = pos[gb] - pos[ga]
                    dv = (V0[dof * b_l:dof * b_l + 3, :] - V0[dof * a_l:dof * a_l + 3, :]) - np.cross((wa / a_bar).T, rab).T
                    if float(np.sqrt(np.sum(dw * dw) + np.sum(dv * dv))) < eps_rig:
                        uf_rig.union(g2l[ga], g2l[gb])
                        nonadj_extra_merges.append((ga, gb))

    # Gather rigid clusters (size >= 2)
    rig_groups = {}
    for l, g in enumerate(active_set):
        rig_groups.setdefault(uf_rig.find(l), []).append(g)
    rig_edges_by_root = {}
    for e in rigid_edges_all:
        ri = uf_rig.find(g2l[e["i"]])
        rj = uf_rig.find(g2l[e["j"]])
        if ri == rj:
            rig_edges_by_root.setdefault(ri, []).append(e)

    clusters = []
    rig_particles = 0
    spans_x = spans_y = spans_z = spans_xy = spans_xyz = False
    max_wrap_dim = 0
    has_sb_cluster = False
    max_sb_size = 0

    for root, cnodes in rig_groups.items():
        if len(cnodes) < 2:
            continue
        rig_particles += len(cnodes)
        cedges = rig_edges_by_root.get(root, [])
        wdim, (wx, wy, wz), cmat_int = _lattice_wrap_info(cnodes, cedges)
        xy_rank = int(np.linalg.matrix_rank(cmat_int[:, :2].astype(float), tol=1e-9)) if len(cmat_int) else 0
        spans_x |= wx
        spans_y |= wy
        spans_z |= wz
        spans_xy |= (xy_rank >= 2)
        spans_xyz |= (wdim >= 3)
        if wdim > max_wrap_dim:
            max_wrap_dim = wdim

        # Also check induced subgraph shear blocking for wrapping clusters (especially wy)
        c_sb = False
        c_relp = 0.0
        if test_cluster_shear and (wy or wx or wz) and len(cedges) > 0:
            # Build induced subgraph of ALL active edges inside cnodes (not only rigid_edges)
            cset = set(cnodes)
            ind_edges = [e for e in edges if e["i"] in cset and e["j"] in cset]
            n2l_c = {g: idx for idx, g in enumerate(cnodes)}
            Rc, cgc, _ = build_rigidity_matrix(ind_edges, cnodes, n2l_c, a_bar, L,
                                               include_rot=include_rot, normalize_rows=True)
            Uc, sc, _ = la.svd(Rc.toarray(), full_matrices=True)
            sc0 = float(sc[0]) if len(sc) > 0 else 0.0
            rc = int(np.sum(sc > tau * sc0)) if sc0 > 0 else 0
            c_sb, c_relp = _check_shear_block_from_svd(Uc, sc, rc, cgc, tol_shear=max(10.0 * tau, 1e-7))
            if c_sb:
                has_sb_cluster = True
                if len(cnodes) > max_sb_size:
                    max_sb_size = len(cnodes)

        clusters.append({
            "size": len(cnodes),
            "n_edges": len(cedges),
            "wrap_dim": wdim,
            "xy_rank": xy_rank,
            "wraps_x": wx, "wraps_y": wy, "wraps_z": wz,
            "shear_blocked": c_sb, "shear_rel_perp": c_relp,
            "nodes": cnodes,
        })

    clusters.sort(key=lambda d: d["size"], reverse=True)
    s_max = clusters[0]["size"] if clusters else 0

    return {
        "mode": mode, "open_bc": open_bc, "include_rot": include_rot,
        "N": N, "N_a": N_a, "N_c": len(edges), "D": total_D, "M": total_M,
        "Z": 2.0 * len(edges) / N_a,
        "C_net": 2.0 * total_M / N_a,
        "C_ind": 2.0 * total_rank / N_a,
        "redundancy": 2.0 * (total_M - total_rank) / N_a,
        "rank": total_rank, "N0": total_D - total_rank, "Nss": total_M - total_rank,
        "rank_by_tau": {t: (rk, 2.0 * rk / N_a, total_D - rk) for t, rk in rank_by_tau.items()},
        "shear_blocked": global_shear_blocked,
        "shear_rel_perp": global_shear_rel_perp,
        "clusters": clusters,
        "n_clusters": len(clusters),
        "f_rig": rig_particles / N_a,
        "f_rig_all": rig_particles / N,
        "s_max": s_max,
        "s_max_frac": s_max / N,
        "spans_x": spans_x, "spans_y": spans_y, "spans_z": spans_z,
        "spans_xy": spans_xy, "spans_xyz": spans_xyz,
        "max_wrap_dim": max_wrap_dim,
        "has_shear_blocking_cluster": has_sb_cluster,
        "max_sb_cluster_size": max_sb_size,
        "nonadj_extra_merges": len(nonadj_extra_merges),
        "max_edge_rig": max_edge_rig,
        "min_edge_nonrig": None if np.isinf(min_edge_nonrig) else float(min_edge_nonrig),
        "min_sv_gap_at_tau": float(min(sv_gaps)) if sv_gaps else None,
    }


def k_neighbor_and_cnet_clusters(pos, radii, L, gamma, contacts, k_thresh=4,
                                 cnet_thresh=6, network="frictional", open_bc=None):
    """Compare connectivity / Goyal k-neighbor / Agrawal C_net-neighbor clusters."""
    N = len(pos)
    mode = "frictional_true" if network == "frictional" else "all_true"
    edges, _ = prepare_contacts(pos, radii, L, gamma, contacts, mode=mode, open_bc=open_bc)

    def _cluster_from_mask(mask, use_edges):
        sel_edges = [e for e in use_edges if mask[e["i"]] and mask[e["j"]]]
        uf = UnionFind(N)
        for e in sel_edges:
            uf.union(e["i"], e["j"])
        groups = {}
        for i in range(N):
            if mask[i]:
                groups.setdefault(uf.find(i), []).append(i)
        e_by_root = {}
        for e in sel_edges:
            ri = uf.find(e["i"])
            e_by_root.setdefault(ri, []).append(e)
        s_max = 0
        mem = 0
        wx_any = wy_any = wz_any = wxy_any = wxyz_any = False
        for root, nodes in groups.items():
            if len(nodes) < 2:
                continue
            mem += len(nodes)
            if len(nodes) > s_max:
                s_max = len(nodes)
            _, (wx, wy, wz), cmat_int = _lattice_wrap_info(nodes, e_by_root.get(root, []))
            xy_rank = int(np.linalg.matrix_rank(cmat_int[:, :2].astype(float), tol=1e-9)) if len(cmat_int) else 0
            wx_any |= wx
            wy_any |= wy
            wz_any |= wz
            wxy_any |= (xy_rank >= 2)
            wxyz_any |= (len(cmat_int) > 0 and int(np.linalg.matrix_rank(cmat_int.astype(float), tol=1e-9)) >= 3)
        return {
            "f_mem_all": mem / N, "s_max": s_max, "s_max_frac": s_max / N,
            "spans_x": wx_any, "spans_y": wy_any, "spans_z": wz_any,
            "spans_xy": wxy_any, "spans_xyz": wxyz_any,
        }

    # Count neighbors and raw constraints per particle
    z_cnt = np.zeros(N, dtype=int)
    c_cnt = np.zeros(N, dtype=int)
    for e in edges:
        z_cnt[e["i"]] += 1
        z_cnt[e["j"]] += 1
        c_cnt[e["i"]] += e["nrows"]
        c_cnt[e["j"]] += e["nrows"]

    return {
        "conn": _cluster_from_mask(z_cnt >= 1, edges),
        f"k>={k_thresh}": _cluster_from_mask(z_cnt >= k_thresh, edges),
        f"C>={cnet_thresh}": _cluster_from_mask(c_cnt >= cnet_thresh, edges),
        "Z_all": float(np.mean(z_cnt)),
        "Z_active": float(np.mean(z_cnt[z_cnt >= 1])) if np.any(z_cnt >= 1) else 0.0,
    }


def check_unilateral_shear_lp(pos, radii, L, gamma, contacts, mu=1.0,
                              network="frictional_true", n_gon=16,
                              inner=True, target_shear=1.0,
                              enforce_sliding_zero_ft=True, slip_dirs=None,
                              fn_min=0.0):
    """LP certificate for unilateral force-and-torque balance carrying shear stress.

    For sticking contacts (state==2): f_n >= fn_min, (f_t1, f_t2) in n-gon
    approximation to disk of radius mu*f_n (inner: cos(pi/n_gon)*mu*f_n, sufficient
    for feasibility; outer: mu*f_n, necessary for feasibility).
    For sliding contacts (state==3):
      - if enforce_sliding_zero_ft: f_t = 0 (unilateral normal only, matching R)
      - elif slip_dirs provided: f_t = -mu * f_n * slip_dir (fixed Coulomb direction)
      - else: full Coulomb cone (static jamming bound)
    Checks whether R_full^T f = 0, f^T c_gamma = target_shear is feasible.
    """
    edges, a_bar = prepare_contacts(pos, radii, L, gamma, contacts, mode=network)
    if not edges:
        return {"feasible": False, "status": "no_edges"}

    active_set = sorted({e["i"] for e in edges} | {e["j"] for e in edges})
    N_a = len(active_set)
    n2l = {g: l for l, g in enumerate(active_set)}
    dof = 6
    n_eq = dof * N_a + 1  # force+torque balance + shear stress = target_shear

    # Build variable layout: each contact has 1 (f_n) or 3 (f_n, f_t1, f_t2) vars
    var_offsets = []
    n_vars = 0
    for e in edges:
        st = e["state"]
        use_cone = (
            (network == "all_stick")
            or (st == 2)
            or (st == 3 and not enforce_sliding_zero_ft and slip_dirs is None)
        )
        var_offsets.append((n_vars, 3 if use_cone else 1, use_cone))
        n_vars += 3 if use_cone else 1

    # Equality matrix A_eq (n_eq, n_vars)
    eq_r, eq_c, eq_v = [], [], []
    ub_r, ub_c, ub_v = [], [], []
    ub_rhs = []
    ub_row = 0

    cos_fac = float(np.cos(np.pi / n_gon)) if inner else 1.0
    angles = np.linspace(0.0, 2.0 * np.pi, n_gon, endpoint=False)
    ca, sa = np.cos(angles), np.sin(angles)

    # Note: force balance convention:
    # row in R for normal is n . (u_j - u_i), so f_n * n is force on j, -f_n * n on i.
    # For repulsive (compressive) contact, force on j from i is +f_n * (-n) = -f_n * n!
    # So we use g_n = -f_n (i.e. compressive force f_n >= 0 contributes -f_n * n on j, +f_n * n on i).
    # Check shear stress: for compressive contact with m_y > 0 (j above i) and n_x < 0 (compressed along x-y),
    # force on j is -f_n * n (+x direction), so V*sigma_xy = sum (L m_y) * (-f_n n_x) = -sum L m_y f_n n_x.
    # That matches (-f)^T c_gamma!
    for e, (off, nvc, use_cone) in zip(edges, var_offsets):
        li, lj = n2l[e["i"]], n2l[e["j"]]
        n, t1, t2 = e["n"], e["t1"], e["t2"]
        my = e["m"][1]
        # Force balance on i and j for f_n (compressive): +n on i, -n on j
        # (wait: if n points i -> j, pushing i and j apart puts force -n on i and +n on j!
        # Let's check: rij = r_j - r_i, n = rij / |rij| points FROM i TO j.
        # Repulsive force pushes i in direction -n and j in direction +n!)
        for k in range(3):
            if n[k] != 0.0:
                eq_r.append(dof * li + k); eq_c.append(off); eq_v.append(-n[k])
                eq_r.append(dof * lj + k); eq_c.append(off); eq_v.append( n[k])
        cg_n = (L * my) * n[0]
        if cg_n != 0.0:
            eq_r.append(n_eq - 1); eq_c.append(off); eq_v.append(cg_n)

        if use_cone:
            # Tangential force f_t = f_t1 t1 + f_t2 t2 acts on j, -f_t on i.
            # Torque on i: (ell_i n) x (-f_t) = -ell_i (n x f_t)
            # Torque on j: (-ell_j n) x (+f_t) = -ell_j (n x f_t)
            for tc, tv in enumerate((t1, t2), start=1):
                nxt = np.cross(n, tv)
                for k in range(3):
                    if tv[k] != 0.0:
                        eq_r.append(dof * li + k); eq_c.append(off + tc); eq_v.append(-tv[k])
                        eq_r.append(dof * lj + k); eq_c.append(off + tc); eq_v.append( tv[k])
                    if nxt[k] != 0.0:
                        eq_r.append(dof * li + 3 + k); eq_c.append(off + tc); eq_v.append(-(e["ell_i"] / a_bar) * nxt[k])
                        eq_r.append(dof * lj + 3 + k); eq_c.append(off + tc); eq_v.append(-(e["ell_j"] / a_bar) * nxt[k])
                cg_t = (L * my) * tv[0]
                if cg_t != 0.0:
                    eq_r.append(n_eq - 1); eq_c.append(off + tc); eq_v.append(cg_t)
            # Cone inequalities: ca*ft1 + sa*ft2 - mu*cos_fac*fn <= 0
            mu_eff = mu * cos_fac
            for m_idx in range(n_gon):
                ub_r.append(ub_row); ub_c.append(off);     ub_v.append(-mu_eff)
                ub_r.append(ub_row); ub_c.append(off + 1); ub_v.append(ca[m_idx])
                ub_r.append(ub_row); ub_c.append(off + 2); ub_v.append(sa[m_idx])
                ub_rhs.append(0.0)
                ub_row += 1
        elif e["state"] == 3 and not enforce_sliding_zero_ft and slip_dirs is not None:
            sd = np.asarray(slip_dirs[e["orig_idx"]], dtype=np.float64)
            sd = sd - np.dot(sd, n) * n
            nsd = np.linalg.norm(sd)
            if nsd > 1e-12:
                sd /= nsd
                ft_vec = -mu * sd  # force on j per unit f_n
                nxf = np.cross(n, ft_vec)
                for k in range(3):
                    eq_r.append(dof * li + k); eq_c.append(off); eq_v.append(-ft_vec[k])
                    eq_r.append(dof * lj + k); eq_c.append(off); eq_v.append( ft_vec[k])
                    eq_r.append(dof * li + 3 + k); eq_c.append(off); eq_v.append(-(e["ell_i"] / a_bar) * nxf[k])
                    eq_r.append(dof * lj + 3 + k); eq_c.append(off); eq_v.append(-(e["ell_j"] / a_bar) * nxf[k])
                eq_r.append(n_eq - 1); eq_c.append(off); eq_v.append((L * my) * ft_vec[0])

    A_eq = sp.coo_matrix((eq_v, (eq_r, eq_c)), shape=(n_eq, n_vars)).tocsc()
    b_eq = np.zeros(n_eq, dtype=np.float64)
    b_eq[-1] = target_shear
    A_ub = sp.coo_matrix((ub_v, (ub_r, ub_c)), shape=(ub_row, n_vars)).tocsc() if ub_row > 0 else None
    b_ub = np.array(ub_rhs, dtype=np.float64) if ub_row > 0 else None

    bounds = []
    c_obj = np.zeros(n_vars, dtype=np.float64)
    for off, nvc, use_cone in var_offsets:
        bounds.append((fn_min, None))
        c_obj[off] = 1.0  # minimize sum f_n for boundedness
        if use_cone:
            bounds.append((None, None))
            bounds.append((None, None))

    res = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                  bounds=bounds, method="highs")
    if (not res.success) and int(res.status) == 4:
        res2 = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq,
                       bounds=bounds, method="highs-ipm")
        if res2.success or int(res2.status) == 2:
            res = res2
    out = {
        "feasible": bool(res.success),
        "status": int(res.status),
        "message": res.message,
        "inner": inner,
        "n_gon": n_gon,
    }
    if res.success:
        fns = np.array([res.x[off] for off, _, _ in var_offsets])
        out["sum_fn"] = float(np.sum(fns))
        out["n_loaded"] = int(np.sum(fns > 1e-8 * np.max(fns)))
        out["frac_loaded"] = float(out["n_loaded"] / len(edges))
        out["max_eq_resid"] = float(np.max(np.abs(A_eq @ res.x - b_eq)))
        out["max_ub_viol"] = float(np.max(A_ub @ res.x - b_ub)) if A_ub is not None else 0.0
    return out
