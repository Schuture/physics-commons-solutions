#!/usr/bin/env python3
"""Mode-resolved analysis of 2D glass eigenvectors, PC-003908.

The original direct QR and OMP routines also serve as cross-checks of the
shell-ordered projection used for the new ensembles. Synthetic controls
use the direct routines. All fractions are squared displacement norms.
"""

import argparse, glob, gzip, json, os, struct, time
from projection import WaveBank, ProjectedDictionary
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scipy.sparse.linalg as spla
import scipy.linalg as la
from scipy.spatial import Voronoi, cKDTree


def load_cfg(path):
    with open(path, "rb") as f:
        N, mtype = struct.unpack("<ii", f.read(8))
        L, gamma = struct.unpack("<dd", f.read(16))
        x = np.frombuffer(f.read(8 * N), dtype=np.float64).copy()
        y = np.frombuffer(f.read(8 * N), dtype=np.float64).copy()
        sigma = np.frombuffer(f.read(8 * N), dtype=np.float64).copy()
        ptype = np.frombuffer(f.read(4 * N), dtype=np.int32).copy()
    return dict(N=N, mtype=mtype, L=L, gamma=gamma, x=x, y=y, sigma=sigma, type=ptype)


def load_hess(path):
    with open(path, "rb") as f:
        N, nnz = struct.unpack("<ii", f.read(8))
        (G_aff,) = struct.unpack("<d", f.read(8))
        Xi = np.frombuffer(f.read(16 * N), dtype=np.float64).copy()
        rs = np.frombuffer(f.read(4 * nnz), dtype=np.int32).copy()
        cs = np.frombuffer(f.read(4 * nnz), dtype=np.int32).copy()
        vs = np.frombuffer(f.read(8 * nnz), dtype=np.float64).copy()
    H = sp.coo_matrix((vs, (rs, cs)), shape=(2 * N, 2 * N)).tocsr()
    H = 0.5 * (H + H.T)
    return H, G_aff, Xi


def load_bulk(path, N):
    with open(path, "rb") as f:
        (K_aff,) = struct.unpack("<d", f.read(8))
        XiP = np.frombuffer(f.read(16 * N), dtype=np.float64).copy()
    return K_aff, XiP


def compute_elastic_moduli(H, G_aff, Xi, K_aff, XiP, N, L):
    """Exact Born + nonaffine shear modulus G and bulk modulus K."""
    # Verify Xi is orthogonal to translations first
    ex = np.zeros(2 * N)
    ex[0::2] = 1.0 / np.sqrt(N)
    ey = np.zeros(2 * N)
    ey[1::2] = 1.0 / np.sqrt(N)
    tr_err = max(abs(ex @ Xi), abs(ey @ Xi), abs(ex @ XiP), abs(ey @ XiP))
    # Fix both coordinates of particle 0. Translation-invariant quadratic
    # forms do not depend on this gauge. For a symmetric matrix, an LU
    # with identical permutations and positive pivots is an LDL^T test
    # for positivity in the pinned subspace.
    keep = np.arange(2, 2 * N)
    Hsub = H[keep, :][:, keep].tocsc()
    lu = spla.splu(
        Hsub,
        permc_spec="MMD_AT_PLUS_A",
        diag_pivot_thresh=0.0,
        options={"SymmetricMode": True, "Equil": False},
    )
    min_pivot = float(lu.U.diagonal().min())
    translation_error = float(max(np.max(abs(H @ ex)), np.max(abs(H @ ey))))
    if (
        min_pivot <= 0
        or not np.array_equal(lu.perm_r, lu.perm_c)
        or translation_error > 1.0e-9
        or tr_err > 1.0e-9
    ):
        raise ValueError("pinned Hessian or translational test failed")
    us = np.zeros(2 * N)
    us[keep] = lu.solve(Xi[keep])
    up = np.zeros(2 * N)
    up[keep] = lu.solve(XiP[keep])
    V = L * L
    G = G_aff - float(Xi @ us) / V
    K = K_aff - float(XiP @ up) / V
    rho = N / V
    cT = np.sqrt(max(G, 0.0) / rho)
    cL = np.sqrt(max(K + G, 0.0) / rho)
    wD = np.sqrt(8.0 * np.pi * rho / (1.0 / max(cT**2, 1e-12) + 1.0 / max(cL**2, 1e-12)))
    return dict(
        G=G,
        G_aff=G_aff,
        K=K,
        K_aff=K_aff,
        cT=cT,
        cL=cL,
        wD=wD,
        tr_err=tr_err,
        min_pivot=min_pivot,
        translation_error=translation_error,
    )


def build_pw_basis(cfg, k_max, k_min=0.0, mode="ball", w_target=None, cT=None, cL=None, shell_frac=0.5):
    """Build orthonormal real T and L plane-wave bases for wavevectors up to k_max."""
    N, L, x, y = cfg["N"], cfg["L"], cfg["x"], cfg["y"]
    dk = 2.0 * np.pi / L
    nmax = int(np.ceil(k_max / dk))
    vecs_T, vecs_L = [], []
    # Omit k=0 and enumerate one of each pair k,-k.
    for nx in range(0, nmax + 1):
        ny_lo = 1 if nx == 0 else -nmax
        for ny in range(ny_lo, nmax + 1):
            kx, ky = nx * dk, ny * dk
            k = np.hypot(kx, ky)
            if k < k_min or k > k_max:
                continue
            khx, khy = kx / k, ky / k
            ptx, pty = -khy, khx
            phase = kx * x + ky * y
            cp, sp_ = np.cos(phase), np.sin(phase)
            add_T = True
            add_L = True
            if mode == "shell" and w_target is not None:
                kT0, kL0 = w_target / cT, w_target / cL
                add_T = abs(k - kT0) <= shell_frac * kT0
                add_L = abs(k - kL0) <= shell_frac * kL0
            if add_T:
                v1 = np.empty(2 * N)
                v1[0::2] = ptx * cp
                v1[1::2] = pty * cp
                v2 = np.empty(2 * N)
                v2[0::2] = ptx * sp_
                v2[1::2] = pty * sp_
                vecs_T.append(v1 / np.linalg.norm(v1))
                vecs_T.append(v2 / np.linalg.norm(v2))
            if add_L:
                v1 = np.empty(2 * N)
                v1[0::2] = khx * cp
                v1[1::2] = khy * cp
                v2 = np.empty(2 * N)
                v2[0::2] = khx * sp_
                v2[1::2] = khy * sp_
                vecs_L.append(v1 / np.linalg.norm(v1))
                vecs_L.append(v2 / np.linalg.norm(v2))

    def ortho(vs):
        if not vs:
            return np.zeros((2 * N, 0))
        M = np.column_stack(vs)
        Q, R = la.qr(M, mode="economic")
        d = np.abs(np.diag(R))
        keep = d > 1e-6
        return Q[:, keep]

    QT = ortho(vecs_T)
    QL = ortho(vecs_L)
    if QT.shape[1] == 0 and QL.shape[1] == 0:
        Qall = np.zeros((2 * N, 0))
    else:
        M = np.hstack([QT, QL])
        Qall, R = la.qr(M, mode="economic")
        d = np.abs(np.diag(R))
        Qall = Qall[:, d > 1e-6]
    return QT, QL, Qall


def build_periodic_neighbors(cfg, r_nn=1.45):
    """Return adjacency list and KDTree distance info using periodic box."""
    L = cfg["L"]
    pts = np.column_stack([cfg["x"] % L, cfg["y"] % L])
    tree = cKDTree(pts, boxsize=L)
    pairs = tree.query_pairs(r_nn, output_type="ndarray")
    N = cfg["N"]
    adj = [[] for _ in range(N)]
    for i, j in pairs:
        adj[i].append(int(j))
        adj[j].append(int(i))
    return adj, tree


def build_periodic_voronoi_neighbors(cfg):
    """Exact periodic Voronoi adjacency via 3x3 tiling."""
    N, L = cfg["N"], cfg["L"]
    x, y = cfg["x"] % L, cfg["y"] % L
    xs, ys, ids = [], [], []
    # Keep central copy at index block 0
    for ox in (0.0, -L, L):
        for oy in (0.0, -L, L):
            xs.append(x + ox)
            ys.append(y + oy)
            ids.append(np.arange(N))
    pts = np.column_stack([np.concatenate(xs), np.concatenate(ys)])
    ids = np.concatenate(ids)
    vor = Voronoi(pts)
    adj = [set() for _ in range(N)]
    for a, b in vor.ridge_points:
        if a < N or b < N:
            ia, ib = int(ids[a]), int(ids[b])
            if ia != ib:
                adj[ia].add(ib)
                adj[ib].add(ia)
    return [sorted(s) for s in adj]


def estimate_r_nn(cfg):
    """Select a post-peak minimum of the radial pair histogram (clamped to [1.2, 1.8]*a0)."""
    N, L = cfg["N"], cfg["L"]
    a0 = L / np.sqrt(N)
    pts = np.column_stack([cfg["x"] % L, cfg["y"] % L])
    tree = cKDTree(pts, boxsize=L)
    pairs = tree.query_pairs(2.0 * a0, output_type="ndarray")
    dx = pts[pairs[:, 1], 0] - pts[pairs[:, 0], 0]
    dy = pts[pairs[:, 1], 1] - pts[pairs[:, 0], 1]
    dx -= L * np.round(dx / L)
    dy -= L * np.round(dy / L)
    rs = np.hypot(dx, dy)
    bins = np.linspace(0.5 * a0, 2.0 * a0, 61)
    hist, edges = np.histogram(rs, bins=bins)
    rc = 0.5 * (edges[:-1] + edges[1:])
    gr = hist / (rc + 1e-12)
    # Peak in [0.7, 1.3]*a0. Minimize over the later bins, then clip.
    ipk = np.argmax(gr * ((rc >= 0.7 * a0) & (rc <= 1.3 * a0)))
    sub = gr[ipk + 1 :]
    if len(sub) == 0:
        return 1.45 * a0
    imin = ipk + 1 + int(np.argmin(sub))
    return float(np.clip(rc[imin], 1.2 * a0, 1.8 * a0))


def neighbor_means(adj):
    """Sparse row-average operator for an adjacency list."""
    degree = np.array([len(js) for js in adj])
    i = np.repeat(np.arange(len(adj)), degree)
    j = np.fromiter((j for js in adj for j in js), dtype=int)
    return sp.csr_matrix((1.0 / degree[i], (i, j)), shape=(len(adj), len(adj)))


def segment_cores(
    psi_res, cfg, adj, tau=5.0, n_min=3, w_min_frac=0.0, r_sep_fac=2.5, normalize_by_fres=True, avg=None
):
    """Method 1 (M1-PWR): connected-component and peak-watershed segmentation of |psi_res|^2."""
    N, L = cfg["N"], cfg["L"]
    a0 = L / np.sqrt(N)
    e = psi_res[0::2] ** 2 + psi_res[1::2] ** 2
    f_res = float(e.sum())
    if f_res < 1e-14:
        return dict(
            K_cc=0,
            K_eff_cc=0.0,
            K_ws=0,
            K_eff_ws=0.0,
            pr_res=0.0,
            centers_cc=[],
            weights_cc=[],
            centers_ws=[],
            weights_ws=[],
        )
    denom = f_res if normalize_by_fres else 1.0
    s = N * e / denom
    pr_res = float(1.0 / (N * np.sum((e / f_res) ** 2)))

    # 1) Connected components above threshold tau
    hot = s > tau
    visited = np.zeros(N, dtype=bool)
    comp_w = []
    comp_centers = []
    for i in np.flatnonzero(hot):
        if visited[i]:
            continue
        stack = [i]
        visited[i] = True
        members = []
        while stack:
            u = stack.pop()
            members.append(u)
            for v in adj[u]:
                if hot[v] and not visited[v]:
                    visited[v] = True
                    stack.append(v)
        w = float(e[members].sum() / denom)
        if len(members) >= n_min and w >= w_min_frac:
            comp_w.append(w)
            imax = members[int(np.argmax(e[members]))]
            comp_centers.append(imax)
    K_cc = len(comp_w)
    if K_cc > 0:
        wa = np.array(comp_w)
        K_eff_cc = float((wa.sum() ** 2) / np.sum(wa**2))
    else:
        K_eff_cc = 0.0

    # 2) Greedy peaks and nearest-peak assignments with periodic distances.
    if avg is None:
        avg = neighbor_means(adj)
    es = 0.5 * (s + avg @ s)
    eligible = (s >= tau) & (es >= 0.55 * tau) & ((avg @ (s > 0.65 * tau)) > 0)
    peaks = []
    px, py = cfg["x"], cfg["y"]
    r_sep2 = (r_sep_fac * a0) ** 2
    for i in np.argsort(-s):
        if s[i] < tau:
            break
        if not eligible[i]:
            continue
        if peaks:
            dx = px[i] - px[peaks]
            dx -= L * np.rint(dx / L)
            dy = py[i] - py[peaks]
            dy -= L * np.rint(dy / L)
            if np.any(dx * dx + dy * dy < r_sep2):
                continue
        peaks.append(int(i))
    ws_w, ws_centers = [], []
    if peaks:
        hot_idx = np.flatnonzero(s > 0.5 * tau)
        dx = px[hot_idx, None] - px[peaks]
        dx -= L * np.rint(dx / L)
        dy = py[hot_idx, None] - py[peaks]
        dy -= L * np.rint(dy / L)
        d2 = dx * dx + dy * dy
        best = np.argmin(d2, axis=1)
        keep = d2[np.arange(len(best)), best] < (3.5 * a0) ** 2
        sums = np.bincount(best[keep], weights=e[hot_idx[keep]] / denom, minlength=len(peaks))
        cnts = np.bincount(best[keep], minlength=len(peaks))
        for j, p in enumerate(peaks):
            if cnts[j] >= n_min and sums[j] >= w_min_frac:
                ws_w.append(float(sums[j]))
                ws_centers.append(int(p))
    K_ws = len(ws_w)
    if K_ws > 0:
        wa = np.array(ws_w)
        K_eff_ws = float((wa.sum() ** 2) / np.sum(wa**2))
    else:
        K_eff_ws = 0.0
    return dict(
        K_cc=K_cc,
        K_eff_cc=K_eff_cc,
        K_ws=K_ws,
        K_eff_ws=K_eff_ws,
        pr_res=pr_res,
        centers_cc=comp_centers,
        weights_cc=comp_w,
        centers_ws=ws_centers,
        weights_ws=ws_w,
    )


def build_clamped_dictionary(cfg, H, R_d_fac=3.2, grid_fac=2.4, n_modes=3, w_cut_fac=10.0, w_ref=None):
    """Method 2 (M2-DICT): Blind uniform grid of clamped-boundary local-Hessian soft modes."""
    N, L, x, y = cfg["N"], cfg["L"], cfg["x"], cfg["y"]
    a0 = L / np.sqrt(N)
    R_d = R_d_fac * a0
    ng = max(3, int(np.round(L / (grid_fac * a0))))
    step = L / ng
    pts = np.column_stack([x % L, y % L])
    tree = cKDTree(pts, boxsize=L)
    H_csr = H.tocsr()

    raw_atoms = []  # (omega, center_xy, indices, vec_local)
    for gx in range(ng):
        for gy in range(ng):
            cx, cy = (gx + 0.5) * step, (gy + 0.5) * step
            idxs = tree.query_ball_point([cx, cy], R_d)
            if len(idxs) < 8:
                continue
            idxs = np.sort(np.array(idxs, dtype=np.int32))
            dofs = np.empty(2 * len(idxs), dtype=np.int32)
            dofs[0::2] = 2 * idxs
            dofs[1::2] = 2 * idxs + 1
            Hloc = H_csr[dofs, :][:, dofs].toarray()
            Hloc = 0.5 * (Hloc + Hloc.T)
            evals, evecs = la.eigh(Hloc)
            for m in range(min(n_modes, len(evals))):
                if evals[m] <= 1e-6:
                    continue
                om = float(np.sqrt(evals[m]))
                if w_ref is not None and om > w_cut_fac * w_ref:
                    continue
                v = evecs[:, m]
                v = v / np.linalg.norm(v)
                raw_atoms.append((om, (cx, cy), dofs, v))

    # Deduplicate overlapping highly-correlated atoms, keeping softer ones first
    raw_atoms.sort(key=lambda t: t[0])
    if not raw_atoms:
        return sp.csc_matrix((2 * N, 0)), np.zeros((0, 2)), np.zeros(0)
    coords = np.array([a[1] for a in raw_atoms])
    data = np.concatenate([a[3] for a in raw_atoms])
    indices = np.concatenate([a[2] for a in raw_atoms])
    ptr = np.cumsum([0] + [len(a[2]) for a in raw_atoms])
    raw = sp.csc_matrix((data, indices, ptr), shape=(2 * N, len(raw_atoms)))
    overlap = (raw.T @ raw).tocsr()
    keep = np.ones(len(raw_atoms), dtype=bool)
    for i, xy in enumerate(coords):
        if not keep[i]:
            continue
        j = overlap.indices[overlap.indptr[i] : overlap.indptr[i + 1]]
        g = overlap.data[overlap.indptr[i] : overlap.indptr[i + 1]]
        j = j[(j > i) & (np.abs(g) > 0.65)]
        if len(j):
            delta = coords[j] - xy
            delta -= L * np.rint(delta / L)
            keep[j[(delta**2).sum(axis=1) < (3.0 * a0) ** 2]] = False
    return raw[:, keep], coords[keep], np.array([a[0] for a in raw_atoms])[keep]


def omp_decompose(
    psi,
    Qall,
    D,
    centers,
    L,
    a0,
    theta_stop=0.02,
    max_K=120,
    sep_fac=2.0,
    max_ovl=0.45,
    D_proj_cache=None,
    scale_theta_by_N=True,
):
    """Direct OMP on projected dictionary atoms.

    Returns plane-wave fraction, fitted fraction, unexplained residual, K_omp, K_eff_omp,
    selected centers, leave-one-out variance weights, and residual curve.
    """
    M = D.shape[1]
    if Qall.shape[1] > 0:
        a_pw = Qall.T @ psi
        psi_pw = Qall @ a_pw
    else:
        psi_pw = np.zeros_like(psi)
    f_pw = float(psi_pw @ psi_pw)
    r0 = psi - psi_pw
    f_res = float(r0 @ r0)
    if M == 0 or f_res < 1e-12:
        return dict(
            f_pw=f_pw,
            f_res=f_res,
            f_qlv=0.0,
            f_unexpl=f_res,
            K_omp=0,
            K_eff_omp=0.0,
            centers=[],
            weights=[],
            sel_idx=[],
            curve=[f_res],
        )

    # Reuse the same projected dictionary for a fixed frequency.
    if D_proj_cache is not None:
        Dp, dnorms, valid = D_proj_cache
        valid = valid.copy()
    else:
        Da = D.toarray()
        if Qall.shape[1] > 0:
            Dp = Da - Qall @ (Qall.T @ Da)
        else:
            Dp = Da.copy()
        dnorms = np.linalg.norm(Dp, axis=0)
        valid = dnorms > 0.35
        Dp[:, valid] /= dnorms[valid]
        Dp[:, ~valid] = 0.0

    r = r0.copy()
    selected = []
    sel_set = set()
    curve = [f_res]
    r_norm2 = f_res
    sep2 = (sep_fac * a0) ** 2
    N2 = len(psi)
    # Heuristic threshold proportional to ln(M)*f_res/N.
    eff_theta = (3.0 * (2.0 * np.log(max(M, 2)) / N2) * f_res) if scale_theta_by_N else theta_stop

    # Incremental Gram-Schmidt on the active basis.
    Q_act = np.zeros((len(psi), 0))
    for _ in range(min(max_K, M)):
        corrs = np.abs(Dp.T @ r)
        # Enforce non-selection & distinctness (spatial + angular overlap)
        corrs[~valid] = -1.0
        for s in sel_set:
            corrs[s] = -1.0
        if selected:
            # Mask atoms too close OR too correlated with already selected atoms
            for idx in np.argsort(-corrs):
                if corrs[idx] < 0:
                    best = -1
                    break
                # Check spatial separation
                cx, cy = centers[idx]
                ok = True
                for s in selected:
                    dx = cx - centers[s, 0]
                    dx -= L * np.round(dx / L)
                    dy = cy - centers[s, 1]
                    dy -= L * np.round(dy / L)
                    if dx * dx + dy * dy < sep2:
                        ok = False
                        break
                    if abs(float(Dp[:, idx] @ Dp[:, s])) > max_ovl:
                        ok = False
                        break
                if ok:
                    best = int(idx)
                    break
            else:
                best = -1
        else:
            best = int(np.argmax(corrs))
            if corrs[best] < 0:
                best = -1
        if best < 0:
            break
        # Trial orthogonalization to compute EXACT incremental R^2 gain
        v = Dp[:, best].copy()
        if Q_act.shape[1] > 0:
            v -= Q_act @ (Q_act.T @ v)
        vn = float(np.linalg.norm(v))
        if vn < 0.35:
            valid[best] = False
            continue
        v /= vn
        gain = float((v @ r) ** 2)
        if gain < eff_theta:
            break
        selected.append(best)
        sel_set.add(best)
        Q_act = np.column_stack([Q_act, v])
        r = r - v * (v @ r)
        r_norm2 = float(r @ r)
        curve.append(r_norm2)

    K = len(selected)
    if K == 0:
        return dict(
            f_pw=f_pw,
            f_res=f_res,
            f_qlv=0.0,
            f_unexpl=f_res,
            K_omp=0,
            K_eff_omp=0.0,
            centers=[],
            weights=[],
            sel_idx=[],
            curve=curve,
        )

    # Joint least squares with a small diagonal regularizer.
    As = Dp[:, selected]
    G_mat = As.T @ As
    b_vec = As.T @ r0
    coef = la.solve(G_mat + 1e-12 * np.eye(K), b_vec, assume_a="pos")
    r_ols = r0 - As @ coef
    f_unexpl = float(r_ols @ r_ols)
    f_qlv = max(0.0, f_res - f_unexpl)
    # In unregularized OLS, removing j increases RSS by coef_j^2 / S_jj.
    Sinv = la.inv(G_mat + 1e-12 * np.eye(K))
    w_loo = (coef**2) / np.maximum(np.diag(Sinv), 1e-12)
    w_sum = float(w_loo.sum())
    K_eff = float((w_sum**2) / np.sum(w_loo**2)) if w_sum > 1e-14 else 0.0
    return dict(
        f_pw=f_pw,
        f_res=f_res,
        f_qlv=f_qlv,
        f_unexpl=f_unexpl,
        K_omp=K,
        K_eff_omp=K_eff,
        centers=[centers[s].tolist() for s in selected],
        weights=w_loo.tolist(),
        sel_idx=selected,
        coef=coef.tolist(),
        curve=curve,
    )


def cr_cluster_baseline(psi, vor_adj, top_frac=0.05, n_min=3, avg=None):
    """Method 3 (M3-CR): Mahajan et al. (arXiv:2409.13169) cage-relative top-5% Voronoi clustering."""
    N = len(vor_adj)
    if avg is None:
        avg = neighbor_means(vor_adj)
    u = psi.reshape(-1, 2)
    e_cr = np.sum((u - avg @ u) ** 2, axis=1)
    thr = np.quantile(e_cr, 1.0 - top_frac)
    hot = e_cr >= thr
    visited = np.zeros(N, dtype=bool)
    sizes = []
    weights = []
    esum = float(e_cr.sum()) + 1e-30
    for i in np.flatnonzero(hot):
        if visited[i]:
            continue
        st = [i]
        visited[i] = True
        mem = []
        while st:
            u = st.pop()
            mem.append(u)
            for v in vor_adj[u]:
                if hot[v] and not visited[v]:
                    visited[v] = True
                    st.append(v)
        if len(mem) >= n_min:
            sizes.append(len(mem))
            weights.append(float(e_cr[mem].sum() / esum))
    K = len(sizes)
    Keff = float((sum(weights) ** 2) / sum(w * w for w in weights)) if K > 0 else 0.0
    return dict(
        K_cr=K, K_eff_cr=Keff, n_hot=int(hot.sum()), mean_size=float(np.mean(sizes)) if K else 0.0
    )


def make_eshelby_quadrupole(cfg, cx, cy, theta, r_core=1.6):
    """Off-dictionary tapered 2D Eshelby-like quadrupole."""
    L, x, y = cfg["L"], cfg["x"], cfg["y"]
    dx = x - cx
    dx -= L * np.round(dx / L)
    dy = y - cy
    dy -= L * np.round(dy / L)
    r2 = dx * dx + dy * dy
    # Rotate into defect frame
    ct, st = np.cos(theta), np.sin(theta)
    xp = ct * dx + st * dy
    yp = -st * dx + ct * dy
    rc = r_core * (L / np.sqrt(cfg["N"]))
    # Untapered field from a stream function. Multiplying by an envelope
    # softens the periodic seam but can introduce divergence.
    # streamfunction Psi(x',y') = x' y' * (r^2 + rc^2)^{-1} => (u_xp, u_yp) = (dPsi/dyp, -dPsi/dxp)
    denom = r2 + rc * rc
    env = np.exp(-r2 / (2.0 * (4.0 * rc) ** 2))
    d_yp = (xp / denom - 2.0 * xp * yp * yp / (denom * denom)) * env
    d_xp = (yp / denom - 2.0 * xp * xp * yp / (denom * denom)) * env
    uxp, uyp = d_yp, -d_xp
    # Rotate back
    ux = ct * uxp - st * uyp
    uy = st * uxp + ct * uyp
    v = np.empty(2 * cfg["N"])
    v[0::2] = ux
    v[1::2] = uy
    v /= np.linalg.norm(v)
    return v


def run_synthetic_validation(
    cfg,
    H,
    el,
    adj,
    vor_adj,
    D,
    centers,
    omegas,
    w_bp,
    tau=5.0,
    theta_stop=0.025,
    alpha_pw=1.5,
    rng_seed=123,
):
    """Nulls, off-dictionary quadrupoles and an in-dictionary sanity test."""
    rng = np.random.default_rng(rng_seed)
    N, L = cfg["N"], cfg["L"]
    a0 = L / np.sqrt(N)
    k_c = alpha_pw * w_bp / el["cT"]
    QT, QL, Qall = build_pw_basis(cfg, k_c)
    # Pre-project dictionary for this frequency
    Da = D.toarray()
    Dp = Da - Qall @ (Qall.T @ Da)
    dnorms = np.linalg.norm(Dp, axis=0)
    valid = dnorms > 0.35
    Dp[:, valid] /= dnorms[valid]
    Dp[:, ~valid] = 0.0
    cache = (Dp, dnorms, valid)

    avg, avg_vor = neighbor_means(adj), neighbor_means(vor_adj)
    # Draw independent linear combinations from the same near-resonant shell.
    kT0 = w_bp / el["cT"]
    _, _, Q_res = build_pw_basis(
        cfg,
        1.3 * kT0,
        k_min=0.7 * kT0,
        mode="shell",
        w_target=w_bp,
        cT=el["cT"],
        cL=el["cL"],
        shell_frac=0.35,
    )
    if Q_res.shape[1] == 0:
        Q_res = Qall

    def random_pw():
        c = rng.standard_normal(Q_res.shape[1])
        v = Q_res @ c
        return v / np.linalg.norm(v)

    results = []
    # Test A: Nulls (pure acoustic wave packet, single transverse PW, random Gaussian vector)
    for kind in ("pure_pw_packet", "single_T_pw", "random_gauss"):
        for rep in range(30):
            if kind == "pure_pw_packet":
                psi = random_pw()
            elif kind == "single_T_pw":
                kT0 = w_bp / el["cT"]
                ang = rng.uniform(0, np.pi)
                dk = 2.0 * np.pi / L
                nx = int(np.round(kT0 * np.cos(ang) / dk))
                ny = int(np.round(kT0 * np.sin(ang) / dk))
                if nx == 0 and ny == 0:
                    nx = 1
                kx, ky = nx * dk, ny * dk
                kk = np.hypot(kx, ky)
                ph = rng.uniform(0, 2 * np.pi)
                v = np.empty(2 * N)
                v[0::2] = (-ky / kk) * np.cos(kx * cfg["x"] + ky * cfg["y"] + ph)
                v[1::2] = (kx / kk) * np.cos(kx * cfg["x"] + ky * cfg["y"] + ph)
                psi = v / np.linalg.norm(v)
            else:
                v = rng.standard_normal(2 * N)
                psi = v / np.linalg.norm(v)
            psi_pw = Qall @ (Qall.T @ psi)
            f_pw = float(psi_pw @ psi_pw)
            psi_res = psi - psi_pw
            m1 = segment_cores(psi_res, cfg, adj, avg=avg, tau=tau)
            m2 = omp_decompose(psi, Qall, D, centers, L, a0, theta_stop=theta_stop, D_proj_cache=cache)
            m3 = cr_cluster_baseline(psi, vor_adj, avg=avg_vor)
            results.append(
                dict(
                    test=kind,
                    K_true=0,
                    f_pw_true=(0.0 if kind == "random_gauss" else 1.0),
                    f_pw_est=f_pw,
                    M_pw=Qall.shape[1],
                    K_cc=m1["K_cc"],
                    K_ws=m1["K_ws"],
                    K_eff_ws=m1["K_eff_ws"],
                    K_omp=m2["K_omp"],
                    K_eff_omp=m2["K_eff_omp"],
                    f_qlv_omp=m2["f_qlv"],
                    K_cr=m3["K_cr"],
                    K_eff_cr=m3["K_eff_cr"],
                    center_recall=np.nan,
                    center_prec=np.nan,
                    max_omp_corr2=float(np.max((Dp.T @ psi_res) ** 2)) if Dp.shape[1] else 0.0,
                    max_s_res=float(
                        np.max(N * (psi_res[0::2] ** 2 + psi_res[1::2] ** 2) / max(1.0 - f_pw, 1e-12))
                    ),
                )
            )

    # Test B: Off-dictionary Eshelby quadrupoles + resonant plane waves
    # Pick well-separated centers randomly
    def pick_centers(K, min_sep=4.5):
        chosen = []
        for _ in range(5000):
            cx, cy = rng.uniform(0, L), rng.uniform(0, L)
            ok = True
            for ox, oy in chosen:
                dx = cx - ox
                dx -= L * np.round(dx / L)
                dy = cy - oy
                dy -= L * np.round(dy / L)
                if dx * dx + dy * dy < (min_sep * a0) ** 2:
                    ok = False
                    break
            if ok:
                chosen.append((cx, cy))
                if len(chosen) == K:
                    return chosen
        return chosen

    for K_true in (1, 2, 4, 8, 12):
        for f_pw_true in (0.0, 0.5, 0.8):
            for rep in range(10):
                cs = pick_centers(K_true, min_sep=4.2)
                if len(cs) < K_true:
                    continue
                qs = [
                    make_eshelby_quadrupole(cfg, cx, cy, rng.uniform(0, np.pi), r_core=1.3)
                    for cx, cy in cs
                ]
                # Random positive weights before normalization
                ws = rng.uniform(0.7, 1.5, size=K_true)
                ws /= np.linalg.norm(ws)
                v_loc = np.zeros(2 * N)
                for w, q in zip(ws, qs):
                    v_loc += w * q
                v_loc /= np.linalg.norm(v_loc)
                v_pw = random_pw()
                psi = np.sqrt(f_pw_true) * v_pw + np.sqrt(1.0 - f_pw_true) * v_loc
                psi /= np.linalg.norm(psi)
                psi_pw = Qall @ (Qall.T @ psi)
                f_pw_est = float(psi_pw @ psi_pw)
                psi_res = psi - psi_pw
                m1 = segment_cores(psi_res, cfg, adj, avg=avg, tau=tau)
                m1_abs = segment_cores(psi_res, cfg, adj, avg=avg, tau=tau, normalize_by_fres=False)
                m2 = omp_decompose(
                    psi, Qall, D, centers, L, a0, theta_stop=theta_stop, D_proj_cache=cache
                )
                m3 = cr_cluster_baseline(psi, vor_adj, avg=avg_vor)
                th_abs = 3.0 * (2.0 * np.log(max(D.shape[1], 2)) / (2.0 * N))
                ws_omp = np.array(m2["weights"]) if m2["weights"] else np.zeros(0)
                # Center recall/precision for M1-ws within 2.5*a0
                est_xy = [(cfg["x"][i], cfg["y"][i]) for i in m1["centers_ws"]]
                hit_true = 0
                for tx, ty in cs:
                    for ex, ey in est_xy:
                        dx = tx - ex
                        dx -= L * np.round(dx / L)
                        dy = ty - ey
                        dy -= L * np.round(dy / L)
                        if dx * dx + dy * dy < (2.5 * a0) ** 2:
                            hit_true += 1
                            break
                hit_est = 0
                for ex, ey in est_xy:
                    for tx, ty in cs:
                        dx = tx - ex
                        dx -= L * np.round(dx / L)
                        dy = ty - ey
                        dy -= L * np.round(dy / L)
                        if dx * dx + dy * dy < (2.5 * a0) ** 2:
                            hit_est += 1
                            break
                results.append(
                    dict(
                        test="eshelby_plus_pw",
                        K_true=K_true,
                        f_pw_true=f_pw_true,
                        f_pw_est=f_pw_est,
                        M_pw=Qall.shape[1],
                        K_cc=m1["K_cc"],
                        K_ws=m1["K_ws"],
                        K_eff_ws=m1["K_eff_ws"],
                        K_cc_abs=m1_abs["K_cc"],
                        K_ws_abs=m1_abs["K_ws"],
                        K_omp=m2["K_omp"],
                        K_eff_omp=m2["K_eff_omp"],
                        K_omp_abs=int(np.sum(ws_omp >= th_abs)),
                        f_qlv_omp=m2["f_qlv"],
                        K_cr=m3["K_cr"],
                        K_eff_cr=m3["K_eff_cr"],
                        center_recall=hit_true / K_true,
                        center_prec=(hit_est / len(est_xy)) if est_xy else 0.0,
                        max_omp_corr2=np.nan,
                        max_s_res=np.nan,
                    )
                )

    # Test C: Real dictionary atoms planted with plane waves (sanity ceiling)
    if D.shape[1] >= 16:
        for K_true in (1, 2, 4, 8):
            for f_pw_true in (0.0, 0.5, 0.8):
                for rep in range(10):
                    # Pick K_true well-separated atoms
                    perm = rng.permutation(D.shape[1])
                    sel = []
                    for idx in perm:
                        cx, cy = centers[idx]
                        ok = True
                        for s in sel:
                            dx = cx - centers[s, 0]
                            dx -= L * np.round(dx / L)
                            dy = cy - centers[s, 1]
                            dy -= L * np.round(dy / L)
                            if dx * dx + dy * dy < (4.2 * a0) ** 2:
                                ok = False
                                break
                        if ok:
                            sel.append(int(idx))
                            if len(sel) == K_true:
                                break
                    if len(sel) < K_true:
                        continue
                    ws = rng.uniform(0.7, 1.5, size=K_true)
                    ws /= np.linalg.norm(ws)
                    v_loc = Da[:, sel] @ ws
                    v_loc /= np.linalg.norm(v_loc)
                    psi = np.sqrt(f_pw_true) * random_pw() + np.sqrt(1.0 - f_pw_true) * v_loc
                    psi /= np.linalg.norm(psi)
                    psi_pw = Qall @ (Qall.T @ psi)
                    f_pw_est = float(psi_pw @ psi_pw)
                    psi_res = psi - psi_pw
                    m1 = segment_cores(psi_res, cfg, adj, avg=avg, tau=tau)
                    m2 = omp_decompose(
                        psi, Qall, D, centers, L, a0, theta_stop=theta_stop, D_proj_cache=cache
                    )
                    m3 = cr_cluster_baseline(psi, vor_adj, avg=avg_vor)
                    # Center recall for M2-OMP
                    est_xy = m2["centers"]
                    true_xy = [centers[s] for s in sel]
                    hit_true = sum(
                        any(
                            (
                                (tx - ex - L * np.round((tx - ex) / L)) ** 2
                                + (ty - ey - L * np.round((ty - ey) / L)) ** 2
                            )
                            < (2.5 * a0) ** 2
                            for ex, ey in est_xy
                        )
                        for tx, ty in true_xy
                    )
                    hit_est = sum(
                        any(
                            (
                                (tx - ex - L * np.round((tx - ex) / L)) ** 2
                                + (ty - ey - L * np.round((ty - ey) / L)) ** 2
                            )
                            < (2.5 * a0) ** 2
                            for tx, ty in true_xy
                        )
                        for ex, ey in est_xy
                    )
                    results.append(
                        dict(
                            test="dict_qlm_plus_pw",
                            K_true=K_true,
                            f_pw_true=f_pw_true,
                            f_pw_est=f_pw_est,
                            M_pw=Qall.shape[1],
                            K_cc=m1["K_cc"],
                            K_ws=m1["K_ws"],
                            K_eff_ws=m1["K_eff_ws"],
                            K_omp=m2["K_omp"],
                            K_eff_omp=m2["K_eff_omp"],
                            f_qlv_omp=m2["f_qlv"],
                            K_cr=m3["K_cr"],
                            K_eff_cr=m3["K_eff_cr"],
                            center_recall=hit_true / K_true,
                            center_prec=(hit_est / len(est_xy)) if est_xy else 0.0,
                            max_omp_corr2=np.nan,
                            max_s_res=np.nan,
                        )
                    )
    return pd.DataFrame(results)


FRACTIONS = (0.22, 0.35, 0.50, 0.70, 0.85, 1.0, 1.18, 1.40, 1.75, 2.20)


def solve_low_spectrum(H, omega_max, block=64):
    """Follow overlapping real shift-invert windows, starting below translation.

    Check overlap of the *actual* Ritz values. This also samples a window
    wider than one block without favoring its center over its edges.
    """
    v0 = np.random.default_rng(312).standard_normal(H.shape[0])
    lam = np.empty(0)
    vectors = []
    sig = -1.0e-4
    while len(lam) == 0 or lam[-1] < omega_max**2:
        ev, ec = spla.eigsh(H, k=block, which="LM", sigma=sig, tol=1.0e-10, v0=v0)
        order = np.argsort(ev)
        ev, ec = ev[order], ec[:, order]
        if len(lam):
            # Require two or more repeated eigenvalues at the join, with no
            # missing interior match. Move the shift left on a gap.
            overlap = int(np.searchsorted(ev, lam[-1] + 1.0e-8, side="right"))
            if overlap < 2:
                if sig <= lam[-1]:
                    raise ArithmeticError("no spectral overlap")
                sig = lam[-1]
                continue
            if overlap == len(ev) or not np.allclose(
                lam[-overlap:], ev[:overlap], rtol=1.0e-8, atol=1.0e-8
            ):
                raise ArithmeticError("inconsistent spectral windows")
        else:
            overlap = 0
        lam = np.concatenate((lam, ev[overlap:]))
        vectors.append(ec[:, overlap:])
        sig = lam[-1] + 0.36 * (ev[-1] - ev[0])
    return lam, np.column_stack(vectors)


def check_spectrum(ev):
    # Reject an unstable sample or additional zero modes instead of silently
    # dropping nonpositive modes. See also the pinned-Hessian check.
    if np.max(np.abs(ev[:2])) > 1.0e-6 or ev[2] <= 1.0e-6:
        raise ValueError("expected precisely two translation modes")
    if np.min(np.diff(ev[2:])) < 1.0e-9:
        raise ValueError("unresolved or duplicated eigenvalues")


def vdos(w_all, el, L, N):
    ws = np.concatenate(w_all)
    edges = np.linspace(0.0, np.quantile(ws, 0.995), 80)
    hist, _ = np.histogram(ws, bins=edges, density=True)
    wc = 0.5 * (edges[:-1] + edges[1:])
    red = hist / wc
    sm = np.convolve(red, [0.25, 0.5, 0.25], mode="same")
    dmean = el.wD.mean()
    ok = (wc >= 0.04 * dmean) & (wc <= 0.65 * dmean)
    w_detected = float(wc[np.argmax(np.where(ok, sm, -1.0))])
    deb = (el.cT.mean() ** (-2) + el.cL.mean() ** (-2)) / (4.0 * np.pi * N / (L * L))
    return pd.DataFrame(
        dict(omega=wc, D_omega=hist, D_over_omega=red, D_over_omega_sm=sm, D_debye_over_omega=deb)
    ), w_detected


def sample_windows(ws, ref, cap, fractions, tail):
    # A mode can belong to neighboring windows or the low tail. It is
    # decomposed once, with the same projector wherever it occurs.
    bins = {}
    if tail:
        for j in range(min(8, len(ws))):
            bins[j] = [-1.0]
    for b in fractions:
        target = b * ref
        which = np.flatnonzero((ws >= 0.9 * target) & (ws <= 1.1 * target))
        if len(which) > cap:
            which = which[np.linspace(0, len(which) - 1, cap, dtype=int)]
        for j in which:
            bins.setdefault(int(j), []).append(b)
    return bins


def get_system(base):
    cfg = load_cfg(base + ".cfg")
    N = cfg["N"]
    H, G_aff, Xi = load_hess(base + ".hess")
    K_aff, XiP = load_bulk(base + ".bulk", N)
    el = compute_elastic_moduli(H, G_aff, Xi, K_aff, XiP, N, cfg["L"])
    if el["G"] <= 0 or el["K"] <= 0:
        raise ValueError(f"nonpositive modulus in {base}")
    el["cfg_id"] = int(os.path.basename(base)[1:])
    return cfg, H, el


def analyze_cfg(cfg, H, el, ev, ec, ref, check_ref, args, ci):
    """Decompose selected eigenvectors. The normalized residual is shared."""
    N, L = cfg["N"], cfg["L"]
    cid = el["cfg_id"]
    ws = np.sqrt(ev)
    bins = sample_windows(ws, ref, args.modes_per_bin, FRACTIONS, True)
    extra = sample_windows(ws, check_ref, args.modes_per_bin, (0.5, 1.0), False) if check_ref else {}
    selected = sorted(set(bins) | set(extra))
    r_nn = estimate_r_nn(cfg)
    adj, _ = build_periodic_neighbors(cfg, r_nn)
    vor = build_periodic_voronoi_neighbors(cfg)
    avg, avg_vor = neighbor_means(adj), neighbor_means(vor)
    D, centers, omegas = build_clamped_dictionary(cfg, H, w_ref=ref)
    if not D.shape[1]:
        raise ValueError("empty dictionary")
    if args.run_synth and ci == 0:
        ds = run_synthetic_validation(
            cfg, H, el, adj, vor, D, centers, omegas, ref, tau=args.tau, alpha_pw=args.alpha_pw
        )
        ds.to_csv(args.outprefix + "_synth.csv", index=False)

    def cutoff(w, alpha=args.alpha_pw):
        return max(alpha * w / el["cT"], 1.05 * 2.0 * np.pi / L)

    kmax = cutoff(ws[selected[-1]])
    sensitive = [j for j in bins if ci < 4 and N <= 1024 and any(b in (0.35, 1.0) for b in bins[j])]
    if sensitive:
        kmax = max(kmax, cutoff(ws[max(sensitive)], 2.5))
    bank = WaveBank(cfg, kmax)
    design = ProjectedDictionary(D, centers, L, bank)
    rows, refits, sens, components = [], [], [], []
    for j in selected:
        om = ws[j]
        psi = ec[:, j]
        eig_err = float(la.norm(H @ psi - ev[j] * psi) / max(1.0, ev[j]))
        if eig_err > 1.0e-7 or abs(psi @ psi - 1.0) > 1.0e-9:
            raise ArithmeticError("bad Ritz vector")
        e = psi[0::2] ** 2 + psi[1::2] ** 2
        pr = 1.0 / (N * (e @ e))
        m = bank.width(cutoff(om))
        r = bank.residual(psi, m)
        f_res = float(r @ r)
        f_pw = 1.0 - f_res
        f_null = m / N
        ft, fl = bank.polarizations(psi, m)
        rel = segment_cores(r, cfg, adj, tau=args.tau, avg=avg)
        tot = segment_cores(r, cfg, adj, tau=args.tau, avg=avg, normalize_by_fres=False)
        fit = design.fit(r, m)
        cr = cr_cluster_baseline(psi, vor, avg=avg_vor)
        wt = np.asarray(fit["weights"])
        active = wt[wt >= design.theta]
        n_abs = len(active)
        eff_abs = active.sum() ** 2 / (active @ active) if n_abs else 0.0
        data = dict(
            cfg_id=cid,
            N=N,
            mode_idx=j,
            omega=om,
            PR=pr,
            N_PR=N * pr,
            M_pw=2 * m,
            f_pw_null=f_null,
            f_pw=f_pw,
            f_pw_exc=(f_pw - f_null) / (1.0 - f_null),
            f_T=ft,
            f_L=fl,
            f_res=f_res,
            pr_res=rel["pr_res"],
            K_cc=rel["K_cc"],
            K_eff_cc=rel["K_eff_cc"],
            K_ws=rel["K_ws"],
            K_eff_ws=rel["K_eff_ws"],
            K_cc_abs=tot["K_cc"],
            K_eff_cc_abs=tot["K_eff_cc"],
            K_ws_abs=tot["K_ws"],
            K_eff_ws_abs=tot["K_eff_ws"],
            K_omp=fit["K_omp"],
            K_eff_omp=fit["K_eff_omp"],
            K_omp_abs=n_abs,
            K_eff_omp_abs=eff_abs,
            K_omp_1pct=int(np.sum(wt >= 0.01)),
            f_qlv_omp=fit["f_qlv"],
            f_unexpl_omp=fit["f_unexpl"],
            K_cr=cr["K_cr"],
            K_eff_cr=cr["K_eff_cr"],
            cT=el["cT"],
            cL=el["cL"],
            G=el["G"],
            om_over_w1=om / (el["cT"] * 2.0 * np.pi / L),
            M_dict=D.shape[1],
            r_nn=r_nn,
            theta_abs=design.theta,
            eig_resid=eig_err,
        )
        for b in bins.get(j, []):
            rows.append(dict(data, bin_fb=b, is_lowest_tail=int(b < 0), om_over_wBP=om / ref, w_ref=ref))
        for b in extra.get(j, []):
            refits.append(
                dict(data, bin_fb=b, is_lowest_tail=0, om_over_wBP=om / check_ref, w_ref=check_ref)
            )
        if 1.0 in bins.get(j, []):
            # Fix eigenvector sign for export. Atom signs can still depend
            # on the LAPACK implementation, so store the signs at their
            # largest-amplitude coordinates for reconstructing coefficients.
            indices = fit["sel_idx"]
            global_sign = np.sign(psi[np.argmax(np.abs(psi))])
            atom_signs = []
            for a in indices:
                col = D.data[D.indptr[a] : D.indptr[a + 1]]
                atom_signs.append(np.sign(col[np.argmax(np.abs(col))]))
            components.append(
                dict(
                    cfg_id=cid,
                    mode_idx=j,
                    omega=om,
                    cc_centers=rel["centers_cc"],
                    cc_weights=rel["weights_cc"],
                    ws_centers=rel["centers_ws"],
                    ws_weights=rel["weights_ws"],
                    atom_ids=indices,
                    atom_centers=centers[indices].tolist(),
                    coefficients=(global_sign * np.asarray(fit["coef"]) * atom_signs).tolist(),
                    loo_weights=fit["weights"],
                )
            )
        if j in sensitive:
            for alpha in (1.25, 1.5, 2.0, 2.5):
                width = bank.width(cutoff(om, alpha))
                res = bank.residual(psi, width)
                for tv in (4.0, 5.0, 6.0):
                    test = segment_cores(res, cfg, adj, tau=tv, avg=avg)
                    for b in bins[j]:
                        if b in (0.35, 1.0):
                            sens.append(
                                dict(
                                    cfg_id=cid,
                                    mode_idx=j,
                                    bin_fb=b,
                                    om_over_wBP=om / ref,
                                    alpha_pw=alpha,
                                    tau=tv,
                                    f_pw=1.0 - res @ res,
                                    M_pw=2 * width,
                                    K_cc=test["K_cc"],
                                    K_ws=test["K_ws"],
                                    K_eff_ws=test["K_eff_ws"],
                                )
                            )
    return rows, refits, sens, components


def save_components(filename, rows):
    """One gzip stream per ensemble, with no path or timestamp in its header."""
    with open(filename, "wb") as dest:
        with gzip.GzipFile(filename="", fileobj=dest, mode="wb", mtime=0) as gz:
            for row in rows:
                line = json.dumps(row, allow_nan=False, separators=(",", ":"), default=int)
                gz.write((line + "\n").encode("utf-8"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--datadir", required=True)
    p.add_argument("--outprefix", required=True)
    p.add_argument(
        "--w_bp", type=float, default=-1.0, help="Nominal frequency. Auto-select at N<=1024 if omitted."
    )
    p.add_argument(
        "--check_ref",
        type=float,
        default=None,
        help="Second reference for half and peak bins. Use 0 for current VDoS peak.",
    )
    p.add_argument("--alpha_pw", type=float, default=1.5)
    p.add_argument("--tau", type=float, default=5.0)
    p.add_argument("--run_synth", action="store_true")
    p.add_argument("--max_cfgs", type=int, default=999)
    p.add_argument("--modes_per_bin", type=int, default=18)
    args = p.parse_args()
    os.makedirs(os.path.dirname(args.outprefix) or ".", exist_ok=True)
    paths = sorted(
        glob.glob(os.path.join(args.datadir, "c*.cfg")), key=lambda f: int(os.path.basename(f)[1:-4])
    )[: args.max_cfgs]
    if not paths or args.modes_per_bin <= 0:
        p.error("supply configurations and a positive sample limit")
    N = load_cfg(paths[0])["N"]
    if N > 1024 and (args.w_bp <= 0 or args.check_ref == 0):
        p.error("supply positive references for N>1024")
    systems = []
    w_all = []
    start = time.time()
    for path in paths:
        cfg, H, el = get_system(path[:-4])
        if cfg["N"] != N:
            raise ValueError("mixed system sizes")
        if N <= 1024:
            ev, ec = la.eigh(H.toarray(), driver="evd")
            check_spectrum(ev)
            ev, ec = ev[2:], ec[:, 2:]
            w_all.append(np.sqrt(ev))
            el.update(n_neg=0, w_min=np.sqrt(ev[0]), w_max=np.sqrt(ev[-1]))
        else:
            ev, ec = None, None
        systems.append((cfg, H, el, ev, ec))
    ref = args.w_bp
    check_ref = args.check_ref
    if w_all:
        dos, det = vdos(w_all, pd.DataFrame([s[2] for s in systems]), systems[0][0]["L"], N)
        dos.to_csv(args.outprefix + "_vdos.csv", index=False)
        if ref <= 0:
            ref = det
        if check_ref == 0:
            check_ref = det
        print(f"Detected peak {det:.7g}.", flush=True)
    print(
        f"N={N}, reference {ref:.7g}, check {check_ref}, pass one {time.time() - start:.1f}s", flush=True
    )
    rows, refits, sensitivity, components = [], [], [], []
    for ci, (cfg, H, el, ev, ec) in enumerate(systems):
        t = time.time()
        if N > 1024:
            ev, ec = solve_low_spectrum(H, 1.10 * max(max(FRACTIONS) * ref, check_ref or 0.0))
            check_spectrum(ev)
            ev, ec = ev[2:], ec[:, 2:]
            el.update(n_neg=0, w_min=np.sqrt(ev[0]), w_max=np.nan)
        out = analyze_cfg(cfg, H, el, ev, ec, ref, check_ref, args, ci)
        for acc, part in zip((rows, refits, sensitivity, components), out):
            acc.extend(part)
        print(
            f"cfg {el['cfg_id']}: {len(out[0])} mode-window rows, {len(out[3])} peak modes, {time.time() - t:.1f}s",
            flush=True,
        )
    pd.DataFrame([s[2] for s in systems]).to_csv(args.outprefix + "_elastic.csv", index=False)
    pd.DataFrame(rows).to_csv(args.outprefix + "_modes.csv", index=False)
    if sensitivity:
        pd.DataFrame(sensitivity).to_csv(args.outprefix + "_sens.csv", index=False)
    if refits:
        pd.DataFrame(refits).to_csv(args.outprefix + "_refit.csv", index=False)
    save_components(args.outprefix + "_components.jsonl.gz", components)
    print(f"Analyzed {len(paths)} configurations in {time.time() - start:.1f}s", flush=True)


if __name__ == "__main__":
    main()
