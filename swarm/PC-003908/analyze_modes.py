#!/usr/bin/env python3
"""Mode-resolved decomposition of harmonic eigenmodes in 2D glasses (PC-003908).

Implements:
  - Exact macroscopic elastic moduli (G, K) and Debye speeds (c_T, c_L)
  - Full diagonalization (N <= 1024) or sparse shift-invert eigsh (N >= 2048)
  - Method 1 (M1-PWR): frequency-adaptive plane-wave projection + null-calibrated
    spatial core segmentation (connected components + peak watershed)
  - Method 2 (M2-DICT): blind clamped-boundary local-Hessian QLV dictionary +
    joint acoustic / sparse Orthogonal Matching Pursuit (OMP)
  - Method 3 (M3-CR): cage-relative top-5% Voronoi clustering (Mahajan et al.
    arXiv:2409.13169 baseline)
  - Planted-truth synthetic validation (pure nulls, off-dictionary Eshelby
    quadrupoles, and harvested real QLM cores)
"""
import argparse, glob, json, os, struct, time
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
    # Remove translational nullspace by pinning uniform translations with rank-2 shift
    # Verify Xi is orthogonal to translations first
    ex = np.zeros(2 * N); ex[0::2] = 1.0 / np.sqrt(N)
    ey = np.zeros(2 * N); ey[1::2] = 1.0 / np.sqrt(N)
    tr_err = max(abs(ex @ Xi), abs(ey @ Xi), abs(ex @ XiP), abs(ey @ XiP))
    # Solve (H + mu*(ex ex^T + ey ey^T)) u = Xi using LinearOperator? No, pin particle 0 + subtract mean!
    # Pinning particle 0 (removing rows/cols 0,1) is exact for any Xi orthogonal to translations!
    keep = np.arange(2, 2 * N)
    Hsub = H[keep, :][:, keep].tocsc()
    lu = spla.splu(Hsub)
    us = np.zeros(2 * N); us[keep] = lu.solve(Xi[keep])
    up = np.zeros(2 * N); up[keep] = lu.solve(XiP[keep])
    # Project out mean translation (doesn't change Xi^T u)
    V = L * L
    G = G_aff - float(Xi @ us) / V
    K = K_aff - float(XiP @ up) / V
    rho = N / V
    cT = np.sqrt(max(G, 0.0) / rho)
    cL = np.sqrt(max(K + G, 0.0) / rho)
    wD = np.sqrt(8.0 * np.pi * rho / (1.0 / max(cT**2, 1e-12) + 1.0 / max(cL**2, 1e-12)))
    return dict(G=G, G_aff=G_aff, K=K, K_aff=K_aff, cT=cT, cL=cL, wD=wD, tr_err=tr_err)


def build_pw_basis(cfg, k_max, k_min=0.0, mode="ball", w_target=None, cT=None, cL=None, shell_frac=0.5):
    """Build orthonormal real T and L plane-wave bases for wavevectors up to k_max."""
    N, L, x, y = cfg["N"], cfg["L"], cfg["x"], cfg["y"]
    dk = 2.0 * np.pi / L
    nmax = int(np.ceil(k_max / dk))
    vecs_T, vecs_L = [], []
    # Include uniform translations only if k_min == 0 and mode == "ball"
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
                v1 = np.empty(2 * N); v1[0::2] = ptx * cp; v1[1::2] = pty * cp
                v2 = np.empty(2 * N); v2[0::2] = ptx * sp_; v2[1::2] = pty * sp_
                vecs_T.append(v1 / np.linalg.norm(v1))
                vecs_T.append(v2 / np.linalg.norm(v2))
            if add_L:
                v1 = np.empty(2 * N); v1[0::2] = khx * cp; v1[1::2] = khy * cp
                v2 = np.empty(2 * N); v2[0::2] = khx * sp_; v2[1::2] = khy * sp_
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
    """Find first minimum of g(r) automatically (clamped to [1.2, 1.8]*a0)."""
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
    # Peak in [0.7, 1.3]*a0, min after peak up to 1.8*a0
    ipk = np.argmax(gr * ((rc >= 0.7 * a0) & (rc <= 1.3 * a0)))
    sub = gr[ipk + 1 :]
    if len(sub) == 0:
        return 1.45 * a0
    imin = ipk + 1 + int(np.argmin(sub))
    return float(np.clip(rc[imin], 1.2 * a0, 1.8 * a0))


def segment_cores(psi_res, cfg, adj, tau=5.0, n_min=3, w_min_frac=0.0, r_sep_fac=2.5, normalize_by_fres=True):
    """Method 1 (M1-PWR): connected-component and peak-watershed segmentation of |psi_res|^2."""
    N, L = cfg["N"], cfg["L"]
    a0 = L / np.sqrt(N)
    e = psi_res[0::2] ** 2 + psi_res[1::2] ** 2
    f_res = float(e.sum())
    if f_res < 1e-14:
        return dict(K_cc=0, K_eff_cc=0.0, K_ws=0, K_eff_ws=0.0, pr_res=0.0, centers_ws=[], weights_ws=[])
    denom = f_res if normalize_by_fres else 1.0
    s = N * e / denom
    pr_res = float(1.0 / (N * np.sum((e / f_res) ** 2)))

    # 1) Connected components above threshold tau
    hot = s > tau
    visited = np.zeros(N, dtype=bool)
    comp_w = []
    comp_centers = []
    for i in range(N):
        if not hot[i] or visited[i]:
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
        K_eff_cc = float((wa.sum() ** 2) / np.sum(wa ** 2))
    else:
        K_eff_cc = 0.0

    # 2) Peak-seeded watershed (handles touching cores; strict null-calibrated threshold!)
    es = np.empty(N)
    for i in range(N):
        if adj[i]:
            es[i] = 0.5 * s[i] + 0.5 * float(np.mean(s[adj[i]]))
        else:
            es[i] = s[i]
    # Strict peak threshold: require actual peak particle s[i] > tau AND smoothed es > 0.75*tau
    # (kills random Gaussian single-particle spikes and raises precision cleanly!)
    r_sep = r_sep_fac * a0
    order = np.argsort(-s)
    peaks = []
    px, py = cfg["x"], cfg["y"]
    for i in order:
        if s[i] < tau:
            break
        if es[i] < 0.55 * tau:
            continue
        # Must have at least 1 neighbor with s > 0.65*tau (rules out isolated noise spikes)
        if not adj[i] or sum(s[j] > 0.65 * tau for j in adj[i]) < 1:
            continue
        ok = True
        for p in peaks:
            dx = px[i] - px[p]; dx -= L * np.round(dx / L)
            dy = py[i] - py[p]; dy -= L * np.round(dy / L)
            if dx * dx + dy * dy < r_sep * r_sep:
                ok = False
                break
        if ok:
            peaks.append(int(i))
    # Assign hot particles (s > 0.5*tau) to nearest peak within 3.5*a0
    ws_w = []
    ws_centers = []
    if peaks:
        p_arr = np.array(peaks)
        hot_idx = np.where(s > 0.5 * tau)[0]
        sums = np.zeros(len(peaks))
        cnts = np.zeros(len(peaks), dtype=int)
        for i in hot_idx:
            dx = px[i] - px[p_arr]; dx -= L * np.round(dx / L)
            dy = py[i] - py[p_arr]; dy -= L * np.round(dy / L)
            d2 = dx * dx + dy * dy
            j = int(np.argmin(d2))
            if d2[j] < (3.5 * a0) ** 2:
                sums[j] += e[i] / denom
                cnts[j] += 1
        for j, p in enumerate(peaks):
            if cnts[j] >= n_min and sums[j] >= w_min_frac:
                ws_w.append(float(sums[j]))
                ws_centers.append(int(p))
    K_ws = len(ws_w)
    if K_ws > 0:
        wa = np.array(ws_w)
        K_eff_ws = float((wa.sum() ** 2) / np.sum(wa ** 2))
    else:
        K_eff_ws = 0.0
    return dict(
        K_cc=K_cc, K_eff_cc=K_eff_cc,
        K_ws=K_ws, K_eff_ws=K_eff_ws,
        pr_res=pr_res,
        centers_cc=comp_centers, weights_cc=comp_w,
        centers_ws=ws_centers, weights_ws=ws_w,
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
    # Store sparse columns in a matrix D (2N x M)
    cols = []
    centers = []
    omegas = []
    rows_l, cols_l, vals_l = [], [], []
    kept_vecs = []
    for om, cxy, dofs, v in raw_atoms:
        # Check overlap with already kept atoms using center proximity + dot product
        dup = False
        for k_idx in range(len(kept_vecs)):
            ocx, ocy = centers[k_idx]
            dx = cxy[0] - ocx; dx -= L * np.round(dx / L)
            dy = cxy[1] - ocy; dy -= L * np.round(dy / L)
            if dx * dx + dy * dy < (3.0 * a0) ** 2:
                # Quick exact dot product via sparse stored dict
                odofs, ov = kept_vecs[k_idx]
                common, i1, i2 = np.intersect1d(dofs, odofs, assume_unique=True, return_indices=True)
                if len(common) > 0:
                    ovl = abs(float(np.dot(v[i1], ov[i2])))
                    if ovl > 0.65:
                        dup = True
                        break
        if dup:
            continue
        col_i = len(kept_vecs)
        kept_vecs.append((dofs, v))
        centers.append(cxy)
        omegas.append(om)
        rows_l.append(dofs)
        cols_l.append(np.full(len(dofs), col_i, dtype=np.int32))
        vals_l.append(v)

    if not kept_vecs:
        return sp.csc_matrix((2 * N, 0)), np.zeros((0, 2)), np.zeros(0)
    D = sp.csc_matrix(
        (np.concatenate(vals_l), (np.concatenate(rows_l), np.concatenate(cols_l))),
        shape=(2 * N, len(kept_vecs)),
    )
    return D, np.array(centers), np.array(omegas)


def omp_decompose(psi, Qall, D, centers, L, a0, theta_stop=0.02, max_K=120,
                  sep_fac=2.0, max_ovl=0.45, D_proj_cache=None, scale_theta_by_N=True):
    """Joint acoustic + sparse local-QLV dictionary Orthogonal Matching Pursuit.

    Returns phonon fraction, QLV fraction, unexplained residual, K_omp, K_eff_omp,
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
        return dict(f_pw=f_pw, f_res=f_res, f_qlv=0.0, f_unexpl=f_res,
                    K_omp=0, K_eff_omp=0.0, centers=[], weights=[], sel_idx=[], curve=[f_res])

    # Project dictionary orthogonal to Qall once (or reuse cache for a fixed frequency band!)
    if D_proj_cache is not None:
        Dp, dnorms, valid = D_proj_cache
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
    # Null-calibrated adaptive threshold: 2.5 * E_null[max_m (v^T r)^2] ~ 2.5 * 2*ln(M)/(2N) * f_res
    eff_theta = (3.0 * (2.0 * np.log(max(M, 2)) / N2) * f_res) if scale_theta_by_N else theta_stop

    # Active basis matrix A (orthonormalized incrementally via Gram-Schmidt for speed!)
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
                gain = float(corrs[idx] ** 2)
                if gain < theta_stop * f_res and gain < theta_stop * 0.5:
                    # Wait: check exact residual-normalized criterion!
                    pass
                # Check spatial separation
                cx, cy = centers[idx]
                ok = True
                for s in selected:
                    dx = cx - centers[s, 0]; dx -= L * np.round(dx / L)
                    dy = cy - centers[s, 1]; dy -= L * np.round(dy / L)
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
        return dict(f_pw=f_pw, f_res=f_res, f_qlv=0.0, f_unexpl=f_res,
                    K_omp=0, K_eff_omp=0.0, centers=[], weights=[], sel_idx=[], curve=curve)

    # Exact joint OLS on Dp[:, selected] and leave-one-out variance contribution
    As = Dp[:, selected]
    G_mat = As.T @ As
    b_vec = As.T @ r0
    coef = la.solve(G_mat + 1e-12 * np.eye(K), b_vec, assume_a="pos")
    r_ols = r0 - As @ coef
    f_unexpl = float(r_ols @ r_ols)
    f_qlv = max(0.0, f_res - f_unexpl)
    # Leave-one-out drop: for OLS with (A^T A)^{-1} = S, dropping j increases RSS by coef_j^2 / S_jj!
    Sinv = la.inv(G_mat + 1e-12 * np.eye(K))
    w_loo = (coef ** 2) / np.maximum(np.diag(Sinv), 1e-12)
    w_sum = float(w_loo.sum())
    K_eff = float((w_sum ** 2) / np.sum(w_loo ** 2)) if w_sum > 1e-14 else 0.0
    return dict(
        f_pw=f_pw, f_res=f_res, f_qlv=f_qlv, f_unexpl=f_unexpl,
        K_omp=K, K_eff_omp=K_eff,
        centers=[centers[s].tolist() for s in selected],
        weights=w_loo.tolist(), sel_idx=selected, curve=curve,
    )


def cr_cluster_baseline(psi, vor_adj, top_frac=0.05, n_min=3):
    """Method 3 (M3-CR): Mahajan et al. (arXiv:2409.13169) cage-relative top-5% Voronoi clustering."""
    N = len(vor_adj)
    ux, uy = psi[0::2], psi[1::2]
    e_cr = np.empty(N)
    for i in range(N):
        nb = vor_adj[i]
        if nb:
            dx = ux[i] - float(np.mean(ux[nb]))
            dy = uy[i] - float(np.mean(uy[nb]))
        else:
            dx, dy = ux[i], uy[i]
        e_cr[i] = dx * dx + dy * dy
    thr = np.quantile(e_cr, 1.0 - top_frac)
    hot = e_cr >= thr
    visited = np.zeros(N, dtype=bool)
    sizes = []
    weights = []
    esum = float(e_cr.sum()) + 1e-30
    for i in range(N):
        if not hot[i] or visited[i]:
            continue
        st = [i]; visited[i] = True; mem = []
        while st:
            u = st.pop(); mem.append(u)
            for v in vor_adj[u]:
                if hot[v] and not visited[v]:
                    visited[v] = True; st.append(v)
        if len(mem) >= n_min:
            sizes.append(len(mem))
            weights.append(float(e_cr[mem].sum() / esum))
    K = len(sizes)
    Keff = float((sum(weights) ** 2) / sum(w * w for w in weights)) if K > 0 else 0.0
    return dict(K_cr=K, K_eff_cr=Keff, n_hot=int(hot.sum()), mean_size=float(np.mean(sizes)) if K else 0.0)


def make_eshelby_quadrupole(cfg, cx, cy, theta, r_core=1.6):
    """Off-dictionary synthetic 2D Eshelby quadrupole (pure-shear core + r^-1 far field)."""
    L, x, y = cfg["L"], cfg["x"], cfg["y"]
    dx = x - cx; dx -= L * np.round(dx / L)
    dy = y - cy; dy -= L * np.round(dy / L)
    r2 = dx * dx + dy * dy
    r = np.sqrt(r2)
    # Rotate into defect frame
    ct, st = np.cos(theta), np.sin(theta)
    xp = ct * dx + st * dy
    yp = -st * dx + ct * dy
    rc = r_core * (L / np.sqrt(cfg["N"]))
    # Smooth regularized Eshelby transverse dipole-quadrupole displacement field:
    # u_r ~ cos(2 phi) * r / (r^2 + rc^2), u_phi ~ -sin(2 phi) * ...
    # Simpler divergence-free regularized quadrupolar vortex (pure shear core):
    # streamfunction Psi(x',y') = x' y' * (r^2 + rc^2)^{-1} => (u_xp, u_yp) = (dPsi/dyp, -dPsi/dxp)
    denom = r2 + rc * rc
    env = np.exp(-r2 / (2.0 * (4.0 * rc) ** 2))  # gentle finite-box taper to avoid PBC kink
    d_yp = (xp / denom - 2.0 * xp * yp * yp / (denom * denom)) * env
    d_xp = (yp / denom - 2.0 * xp * xp * yp / (denom * denom)) * env
    uxp, uyp = d_yp, -d_xp
    # Rotate back
    ux = ct * uxp - st * uyp
    uy = st * uxp + ct * uyp
    v = np.empty(2 * cfg["N"])
    v[0::2] = ux; v[1::2] = uy
    v /= np.linalg.norm(v)
    return v


def run_synthetic_validation(cfg, H, el, adj, vor_adj, D, centers, omegas, w_bp,
                             tau=5.0, theta_stop=0.025, alpha_pw=1.5, rng_seed=123):
    """Comprehensive planted-truth test (no inverse crime!)."""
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

    # Also build an off-dictionary larger-radius clamped dictionary (R_d=4.0, offset grid) for Test C
    def random_pw():
        # Resonant acoustic wave packet near w_bp
        dk = 2.0 * np.pi / L
        kT0 = w_bp / el["cT"]
        QT_res, QL_res, Q_res = build_pw_basis(cfg, 1.3 * kT0, k_min=0.7 * kT0, mode="shell",
                                               w_target=w_bp, cT=el["cT"], cL=el["cL"], shell_frac=0.35)
        if Q_res.shape[1] == 0:
            Q_res = Qall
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
                if nx == 0 and ny == 0: nx = 1
                kx, ky = nx * dk, ny * dk; kk = np.hypot(kx, ky)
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
            m1 = segment_cores(psi_res, cfg, adj, tau=tau)
            m2 = omp_decompose(psi, Qall, D, centers, L, a0, theta_stop=theta_stop, D_proj_cache=cache)
            m3 = cr_cluster_baseline(psi, vor_adj)
            results.append(dict(
                test=kind, K_true=0, f_pw_true=(0.0 if kind == "random_gauss" else 1.0),
                f_pw_est=f_pw, M_pw=Qall.shape[1],
                K_cc=m1["K_cc"], K_ws=m1["K_ws"], K_eff_ws=m1["K_eff_ws"],
                K_omp=m2["K_omp"], K_eff_omp=m2["K_eff_omp"], f_qlv_omp=m2["f_qlv"],
                K_cr=m3["K_cr"], K_eff_cr=m3["K_eff_cr"],
                center_recall=np.nan, center_prec=np.nan, max_omp_corr2=float(np.max((Dp.T @ psi_res) ** 2)) if Dp.shape[1] else 0.0,
                max_s_res=float(np.max(N * (psi_res[0::2]**2 + psi_res[1::2]**2) / max(1.0 - f_pw, 1e-12))),
            ))

    # Test B: Off-dictionary Eshelby quadrupoles + resonant plane waves
    # Pick well-separated centers randomly
    def pick_centers(K, min_sep=4.5):
        chosen = []
        for _ in range(5000):
            cx, cy = rng.uniform(0, L), rng.uniform(0, L)
            ok = True
            for ox, oy in chosen:
                dx = cx - ox; dx -= L * np.round(dx / L)
                dy = cy - oy; dy -= L * np.round(dy / L)
                if dx * dx + dy * dy < (min_sep * a0) ** 2:
                    ok = False; break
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
                qs = [make_eshelby_quadrupole(cfg, cx, cy, rng.uniform(0, np.pi), r_core=1.3) for cx, cy in cs]
                # Random equal-ish weights (range 1..2)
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
                m1 = segment_cores(psi_res, cfg, adj, tau=tau)
                m1_abs = segment_cores(psi_res, cfg, adj, tau=tau, normalize_by_fres=False)
                m2 = omp_decompose(psi, Qall, D, centers, L, a0, theta_stop=theta_stop, D_proj_cache=cache)
                m3 = cr_cluster_baseline(psi, vor_adj)
                th_abs = 3.0 * (2.0 * np.log(max(D.shape[1], 2)) / (2.0 * N))
                ws_omp = np.array(m2["weights"]) if m2["weights"] else np.zeros(0)
                # Center recall/precision for M1-ws within 2.5*a0
                est_xy = [(cfg["x"][i], cfg["y"][i]) for i in m1["centers_ws"]]
                hit_true = 0
                for tx, ty in cs:
                    for ex, ey in est_xy:
                        dx = tx - ex; dx -= L * np.round(dx / L)
                        dy = ty - ey; dy -= L * np.round(dy / L)
                        if dx * dx + dy * dy < (2.5 * a0) ** 2:
                            hit_true += 1; break
                hit_est = 0
                for ex, ey in est_xy:
                    for tx, ty in cs:
                        dx = tx - ex; dx -= L * np.round(dx / L)
                        dy = ty - ey; dy -= L * np.round(dy / L)
                        if dx * dx + dy * dy < (2.5 * a0) ** 2:
                            hit_est += 1; break
                results.append(dict(
                    test="eshelby_plus_pw", K_true=K_true, f_pw_true=f_pw_true,
                    f_pw_est=f_pw_est, M_pw=Qall.shape[1],
                    K_cc=m1["K_cc"], K_ws=m1["K_ws"], K_eff_ws=m1["K_eff_ws"],
                    K_cc_abs=m1_abs["K_cc"], K_ws_abs=m1_abs["K_ws"],
                    K_omp=m2["K_omp"], K_eff_omp=m2["K_eff_omp"],
                    K_omp_abs=int(np.sum(ws_omp >= th_abs)), f_qlv_omp=m2["f_qlv"],
                    K_cr=m3["K_cr"], K_eff_cr=m3["K_eff_cr"],
                    center_recall=hit_true / K_true,
                    center_prec=(hit_est / len(est_xy)) if est_xy else 0.0,
                    max_omp_corr2=np.nan, max_s_res=np.nan,
                ))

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
                            dx = cx - centers[s, 0]; dx -= L * np.round(dx / L)
                            dy = cy - centers[s, 1]; dy -= L * np.round(dy / L)
                            if dx * dx + dy * dy < (4.2 * a0) ** 2:
                                ok = False; break
                        if ok:
                            sel.append(int(idx))
                            if len(sel) == K_true:
                                break
                    if len(sel) < K_true:
                        continue
                    ws = rng.uniform(0.7, 1.5, size=K_true); ws /= np.linalg.norm(ws)
                    v_loc = Da[:, sel] @ ws
                    v_loc /= np.linalg.norm(v_loc)
                    psi = np.sqrt(f_pw_true) * random_pw() + np.sqrt(1.0 - f_pw_true) * v_loc
                    psi /= np.linalg.norm(psi)
                    psi_pw = Qall @ (Qall.T @ psi)
                    f_pw_est = float(psi_pw @ psi_pw)
                    psi_res = psi - psi_pw
                    m1 = segment_cores(psi_res, cfg, adj, tau=tau)
                    m2 = omp_decompose(psi, Qall, D, centers, L, a0, theta_stop=theta_stop, D_proj_cache=cache)
                    m3 = cr_cluster_baseline(psi, vor_adj)
                    # Center recall for M2-OMP
                    est_xy = m2["centers"]
                    true_xy = [centers[s] for s in sel]
                    hit_true = sum(any(((tx-ex - L*np.round((tx-ex)/L))**2 + (ty-ey - L*np.round((ty-ey)/L))**2) < (2.5*a0)**2 for ex,ey in est_xy) for tx,ty in true_xy)
                    hit_est = sum(any(((tx-ex - L*np.round((tx-ex)/L))**2 + (ty-ey - L*np.round((ty-ey)/L))**2) < (2.5*a0)**2 for tx,ty in true_xy) for ex,ey in est_xy)
                    results.append(dict(
                        test="dict_qlm_plus_pw", K_true=K_true, f_pw_true=f_pw_true,
                        f_pw_est=f_pw_est, M_pw=Qall.shape[1],
                        K_cc=m1["K_cc"], K_ws=m1["K_ws"], K_eff_ws=m1["K_eff_ws"],
                        K_omp=m2["K_omp"], K_eff_omp=m2["K_eff_omp"], f_qlv_omp=m2["f_qlv"],
                        K_cr=m3["K_cr"], K_eff_cr=m3["K_eff_cr"],
                        center_recall=hit_true / K_true,
                        center_prec=(hit_est / len(est_xy)) if est_xy else 0.0,
                        max_omp_corr2=np.nan, max_s_res=np.nan,
                    ))
    return pd.DataFrame(results)


def solve_modes_for_cfg(H, N, w_targets=None, k_per_target=35, full_max_N=1024):
    """Exact harmonic eigenmodes. Full eigh for N <= full_max_N; sparse shift-invert eigsh otherwise."""
    if N <= full_max_N:
        Hd = H.toarray()
        evals, evecs = la.eigh(Hd)
        return evals, evecs
    # Sparse shift-invert around requested target frequencies
    all_ev, all_ec = [], []
    # Also grab lowest 25 modes above translations (sigma = 1e-3)
    for wt in w_targets:
        sig = float(wt * wt)
        try:
            ev, ec = spla.eigsh(H, k=k_per_target, sigma=sig, which="LM", tol=1e-9)
            order = np.argsort(ev)
            ev, ec = ev[order], ec[:, order]
            # Verify residual
            for j in range(len(ev)):
                if ev[j] > 1e-6:
                    res = np.linalg.norm(H @ ec[:, j] - ev[j] * ec[:, j])
                    if res < 1e-6 * max(1.0, abs(ev[j])):
                        all_ev.append(ev[j])
                        all_ec.append(ec[:, j])
        except Exception as e:
            print(f"  eigsh warning at w={wt:.3f}: {e}")
    if not all_ev:
        return np.zeros(0), np.zeros((2 * N, 0))
    ev = np.array(all_ev)
    ec = np.column_stack(all_ec)
    # Deduplicate near-identical eigenvalues (same mode found by two shifts)
    order = np.argsort(ev)
    ev, ec = ev[order], ec[:, order]
    keep = [0]
    for j in range(1, len(ev)):
        if abs(ev[j] - ev[keep[-1]]) < 1e-7 * max(1.0, ev[j]) and abs(float(ec[:, j] @ ec[:, keep[-1]])) > 0.9:
            continue
        keep.append(j)
    return ev[keep], ec[:, keep]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--datadir", required=True)
    ap.add_argument("--outprefix", required=True)
    ap.add_argument("--w_bp", type=float, default=-1.0, help="Precomputed w_BP (else auto-detect from full VDoS)")
    ap.add_argument("--alpha_pw", type=float, default=1.5)
    ap.add_argument("--tau", type=float, default=5.0)
    ap.add_argument("--theta_stop", type=float, default=0.025)
    ap.add_argument("--run_synth", action="store_true")
    ap.add_argument("--max_cfgs", type=int, default=999)
    ap.add_argument("--modes_per_bin", type=int, default=18)
    args = ap.parse_args()

    cfgs_paths = sorted(glob.glob(os.path.join(args.datadir, "c*.cfg")),
                        key=lambda p: int(os.path.basename(p)[1:-4]))
    cfgs_paths = cfgs_paths[: args.max_cfgs]
    print(f"Loaded {len(cfgs_paths)} configs from {args.datadir}")

    # Pass 1: elastic moduli + full VDoS (if N <= 1024) to determine w_BP cleanly
    el_list = []
    all_w_dos = []
    all_wT_dos = []
    N0 = None
    for cp in cfgs_paths:
        base = cp[:-4]
        cfg = load_cfg(cp)
        N0 = cfg["N"]
        H, G_aff, Xi = load_hess(base + ".hess")
        K_aff, XiP = load_bulk(base + ".bulk", N0)
        el = compute_elastic_moduli(H, G_aff, Xi, K_aff, XiP, N0, cfg["L"])
        el["cfg_id"] = int(os.path.basename(cp)[1:-4])
        if N0 <= 1024:
            ev, ec = la.eigh(H.toarray())
            pos = ev > 1e-6
            evp = ev[pos]
            w = np.sqrt(evp)
            el["n_neg"] = int(np.sum(ev < -1e-6))
            el["w_min"] = float(w[0]) if len(w) else np.nan
            el["w_max"] = float(w[-1]) if len(w) else np.nan
            all_w_dos.append(w)
        else:
            el["n_neg"] = 0
            el["w_min"] = np.nan
            el["w_max"] = np.nan
        el_list.append(el)

    df_el = pd.DataFrame(el_list)
    mean_cT = float(df_el["cT"].mean())
    mean_cL = float(df_el["cL"].mean())
    mean_wD = float(df_el["wD"].mean())
    print(f"N={N0}: G={df_el['G'].mean():.3f}±{df_el['G'].std():.3f}, K={df_el['K'].mean():.3f}, "
          f"cT={mean_cT:.3f}, cL={mean_cL:.3f}, wD={mean_wD:.3f}, n_neg_tot={df_el['n_neg'].sum()}")

    # Compute VDoS and w_BP if full spectrum available
    w_bp = args.w_bp
    if all_w_dos:
        ws = np.concatenate(all_w_dos)
        bins = np.linspace(0.0, np.quantile(ws, 0.995), 80)
        hist, edges = np.histogram(ws, bins=bins, density=True)
        wc = 0.5 * (edges[:-1] + edges[1:])
        red = hist / np.maximum(wc, 1e-12)
        # Smooth mildly and pick peak in [0.05, 0.6]*wD
        mask = (wc >= 0.04 * mean_wD) & (wc <= 0.65 * mean_wD)
        kernel = np.array([0.25, 0.5, 0.25])
        red_sm = np.convolve(red, kernel, mode="same")
        idx_bp = np.argmax(np.where(mask, red_sm, -1.0))
        w_bp_det = float(wc[idx_bp])
        if w_bp <= 0:
            w_bp = w_bp_det
        df_dos = pd.DataFrame(dict(omega=wc, D_omega=hist, D_over_omega=red, D_over_omega_sm=red_sm,
                                   D_debye_over_omega=float(1.0 / (4.0 * np.pi * (N0 / (df_el['G'].mean()/mean_cT**2)) )) if False else
                                   (1.0 / (4.0 * np.pi * float(N0 / (load_cfg(cfgs_paths[0])["L"] ** 2))) * (1.0 / mean_cT**2 + 1.0 / mean_cL**2))))
        df_dos.to_csv(args.outprefix + "_vdos.csv", index=False)
        print(f"Detected w_BP = {w_bp_det:.4f} (using w_BP = {w_bp:.4f}, w_BP/w_D = {w_bp/mean_wD:.4f})")
    else:
        assert w_bp > 0, "Must pass --w_bp for N > 1024"

    df_el.to_csv(args.outprefix + "_elastic.csv", index=False)

    # Frequency bin centers relative to w_BP
    frac_bins = [0.22, 0.35, 0.50, 0.70, 0.85, 1.00, 1.18, 1.40, 1.75, 2.20]
    w_targets = [f * w_bp for f in frac_bins]

    # Run synthetic validation on config 0 if requested
    if args.run_synth:
        t0 = time.time()
        cp0 = cfgs_paths[0]; base0 = cp0[:-4]
        cfg0 = load_cfg(cp0)
        H0, G_aff0, Xi0 = load_hess(base0 + ".hess")
        K_aff0, XiP0 = load_bulk(base0 + ".bulk", cfg0["N"])
        el0 = compute_elastic_moduli(H0, G_aff0, Xi0, K_aff0, XiP0, cfg0["N"], cfg0["L"])
        r_nn0 = estimate_r_nn(cfg0)
        adj0, _ = build_periodic_neighbors(cfg0, r_nn0)
        vor0 = build_periodic_voronoi_neighbors(cfg0)
        D0, cen0, om0 = build_clamped_dictionary(cfg0, H0, w_ref=w_bp, w_cut_fac=10.0)
        print(f"Synth cfg0: r_nn={r_nn0:.3f}, dict_atoms={D0.shape[1]}, running planted-truth tests...")
        df_syn = run_synthetic_validation(cfg0, H0, el0, adj0, vor0, D0, cen0, om0, w_bp,
                                          tau=args.tau, theta_stop=args.theta_stop, alpha_pw=args.alpha_pw)
        df_syn.to_csv(args.outprefix + "_synth.csv", index=False)
        print(f"Synth done in {time.time()-t0:.1f}s ({len(df_syn)} trials)")

    # Pass 2: Mode-resolved decomposition across ensemble
    rows = []
    # Also run a sensitivity subset on first 5 configs (varying alpha_pw, tau, theta_stop)
    sens_rows = []
    # Use fixed 15s cap? For N >= 2048, skip redundant sensitivity loops on large matrices if ci>=2
    for ci, cp in enumerate(cfgs_paths):
        t0 = time.time()
        cid = int(os.path.basename(cp)[1:-4])
        base = cp[:-4]
        cfg = load_cfg(cp)
        N, L = cfg["N"], cfg["L"]
        a0 = L / np.sqrt(N)
        H, G_aff, Xi = load_hess(base + ".hess")
        K_aff, XiP = load_bulk(base + ".bulk", N)
        el = compute_elastic_moduli(H, G_aff, Xi, K_aff, XiP, N, L)
        if el["G"] <= 0:
            continue
        r_nn = estimate_r_nn(cfg)
        adj, _ = build_periodic_neighbors(cfg, r_nn)
        vor_adj = build_periodic_voronoi_neighbors(cfg)
        D, centers, omegas = build_clamped_dictionary(cfg, H, w_ref=w_bp, w_cut_fac=10.0)
        Da = D.toarray()

        ev, ec = solve_modes_for_cfg(H, N, w_targets=w_targets, k_per_target=max(20, args.modes_per_bin + 6))
        pos = ev > 1e-6
        ev, ec = ev[pos], ec[:, pos]
        ws = np.sqrt(ev)

        # Pick modes near each frequency target bin (plus lowest 8 modes for the isolated tail!)
        selected_indices = set()
        low_idxs = list(range(min(8, len(ws))))
        for idx in low_idxs:
            selected_indices.add((idx, -1.0))  # tagged as lowest tail
        for fb in frac_bins:
            wt = fb * w_bp
            lo, hi = wt * 0.90, wt * 1.10
            cand = np.where((ws >= lo) & (ws <= hi))[0]
            if len(cand) > args.modes_per_bin:
                # Sample evenly across the window
                pick = cand[np.linspace(0, len(cand) - 1, args.modes_per_bin, dtype=int)]
            else:
                pick = cand
            for idx in pick:
                selected_indices.add((int(idx), fb))

        # Cache PW basis & projected dictionary per rounded bin frequency
        pw_cache = {}
        for midx, bin_fb in sorted(selected_indices):
            om = float(ws[midx])
            psi = ec[:, midx]
            # Participation ratio PR = (1/N) / sum |psi_i|^4
            e_full = psi[0::2] ** 2 + psi[1::2] ** 2
            pr = float(1.0 / (N * np.sum(e_full ** 2)))
            # Use bin-center k_c (or exact mode k_c) rounded to 1% for caching
            w_key = round(om / w_bp, 2)
            if w_key not in pw_cache:
                k_c = args.alpha_pw * om / el["cT"]
                # Ensure at least first nonzero k shell is included
                k_c = max(k_c, 1.05 * 2.0 * np.pi / L)
                QT, QL, Qall = build_pw_basis(cfg, k_c)
                if Da.shape[1] > 0:
                    Dp = Da - Qall @ (Qall.T @ Da)
                    dn = np.linalg.norm(Dp, axis=0)
                    val = dn > 0.35
                    Dp[:, val] /= dn[val]
                    Dp[:, ~val] = 0.0
                else:
                    Dp, dn, val = Da, np.zeros(0), np.zeros(0, dtype=bool)
                pw_cache[w_key] = (QT, QL, Qall, (Dp, dn, val))
            QT, QL, Qall, dcache = pw_cache[w_key]
            f_T = float(np.sum((QT.T @ psi) ** 2)) if QT.shape[1] else 0.0
            f_L = float(np.sum((QL.T @ psi) ** 2)) if QL.shape[1] else 0.0
            psi_pw = Qall @ (Qall.T @ psi) if Qall.shape[1] else np.zeros_like(psi)
            f_pw = float(psi_pw @ psi_pw)
            psi_res = psi - psi_pw
            M_pw = Qall.shape[1]
            f_null = M_pw / (2.0 * N)
            f_pw_exc = (f_pw - f_null) / max(1.0 - f_null, 1e-12)

            m1 = segment_cores(psi_res, cfg, adj, tau=args.tau, normalize_by_fres=True)
            m1_abs = segment_cores(psi_res, cfg, adj, tau=args.tau, normalize_by_fres=False)
            m2 = omp_decompose(psi, Qall, D, centers, L, a0, theta_stop=args.theta_stop, D_proj_cache=dcache)
            m3 = cr_cluster_baseline(psi, vor_adj)
            # Null-calibrated absolute mode-energy count in OMP (rejects weak non-affine acoustic dressing!)
            M_d = D.shape[1]
            th_abs = 3.0 * (2.0 * np.log(max(M_d, 2)) / (2.0 * N))
            ws_omp = np.array(m2["weights"]) if m2["weights"] else np.zeros(0)
            k_omp_abs = int(np.sum(ws_omp >= th_abs))
            ws_abs = ws_omp[ws_omp >= th_abs]
            keff_omp_abs = float((ws_abs.sum() ** 2) / np.sum(ws_abs ** 2)) if len(ws_abs) else 0.0
            k_omp_1pct = int(np.sum(ws_omp >= 0.01))
            rows.append(dict(
                cfg_id=cid, N=N, mode_idx=midx, omega=om, om_over_wBP=om / w_bp, bin_fb=bin_fb,
                PR=pr, N_PR=N * pr,
                M_pw=M_pw, f_pw_null=f_null, f_pw=f_pw, f_pw_exc=f_pw_exc, f_T=f_T, f_L=f_L,
                f_res=1.0 - f_pw, pr_res=m1["pr_res"],
                K_cc=m1["K_cc"], K_eff_cc=m1["K_eff_cc"],
                K_ws=m1["K_ws"], K_eff_ws=m1["K_eff_ws"],
                K_cc_abs=m1_abs["K_cc"], K_eff_cc_abs=m1_abs["K_eff_cc"],
                K_ws_abs=m1_abs["K_ws"], K_eff_ws_abs=m1_abs["K_eff_ws"],
                K_omp=m2["K_omp"], K_eff_omp=m2["K_eff_omp"],
                K_omp_abs=k_omp_abs, K_eff_omp_abs=keff_omp_abs, K_omp_1pct=k_omp_1pct,
                f_qlv_omp=m2["f_qlv"], f_unexpl_omp=m2["f_unexpl"],
                K_cr=m3["K_cr"], K_eff_cr=m3["K_eff_cr"],
                cT=el["cT"], cL=el["cL"], G=el["G"],
                is_lowest_tail=int(bin_fb < 0),
                om_over_w1=om / (el["cT"] * 2.0 * np.pi / L),
            ))

            # Sensitivity check near BP (0.9 <= w/w_BP <= 1.1) and tail on first 5 configs
            if ci < 4 and N <= 1024 and (bin_fb == 1.00 or bin_fb == 0.35):
                for a_p in (1.25, 1.5, 2.0, 2.5):
                    kc_s = max(a_p * om / el["cT"], 1.05 * 2.0 * np.pi / L)
                    _, _, Qa_s = build_pw_basis(cfg, kc_s)
                    pr_s = psi - Qa_s @ (Qa_s.T @ psi)
                    fp_s = 1.0 - float(pr_s @ pr_s)
                    for tv in (4.0, 5.0, 6.0):
                        ms = segment_cores(pr_s, cfg, adj, tau=tv)
                        sens_rows.append(dict(
                            cfg_id=cid, bin_fb=bin_fb, om_over_wBP=om / w_bp,
                            alpha_pw=a_p, tau=tv, f_pw=fp_s, M_pw=Qa_s.shape[1],
                            K_cc=ms["K_cc"], K_ws=ms["K_ws"], K_eff_ws=ms["K_eff_ws"],
                        ))
        print(f"  cfg {cid} (N={N}): {len(selected_indices)} modes, dict={D.shape[1]}, dt={time.time()-t0:.1f}s")

    df = pd.DataFrame(rows)
    df.to_csv(args.outprefix + "_modes.csv", index=False)
    if sens_rows:
        pd.DataFrame(sens_rows).to_csv(args.outprefix + "_sens.csv", index=False)
    print(f"Saved {len(df)} decomposed modes to {args.outprefix}_modes.csv")


if __name__ == "__main__":
    main()
