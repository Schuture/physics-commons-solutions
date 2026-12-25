#!/usr/bin/env python3
"""Static unloaded geometric feature extraction & cross-glass plasticity transfer (PC-001857).

Zero leakage guarantees:
  - Features read ONLY c*.cfg (positions x, y, box L; plus sigma ONLY for the
    separate radius-aware baseline comparison). No forces, stresses, energies,
    Hessians, vibrational modes, or shear labels enter feature extraction.
  - Train/test splits and CV folds are grouped strictly by independent configuration ID.
  - Scaling ablations: 'raw' (unscaled), 'r1' (normalized by first g(r) peak r_1),
    'r1_z' (r_1-normalized + unsupervised per-glass static standardization).
"""
import argparse, glob, json, os, struct, time
import numpy as np
import pandas as pd
from scipy.spatial import Voronoi, cKDTree
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression, Ridge
from sklearn.ensemble import HistGradientBoostingClassifier
from sklearn.neural_network import MLPClassifier


def load_cfg(path):
    with open(path, "rb") as f:
        N, mtype = struct.unpack("<ii", f.read(8))
        L, gamma = struct.unpack("<dd", f.read(16))
        x = np.frombuffer(f.read(8 * N), dtype=np.float64).copy()
        y = np.frombuffer(f.read(8 * N), dtype=np.float64).copy()
        sigma = np.frombuffer(f.read(8 * N), dtype=np.float64).copy()
        ptype = np.frombuffer(f.read(4 * N), dtype=np.int32).copy()
    return dict(N=N, mtype=mtype, L=L, gamma=gamma, x=x, y=y, sigma=sigma, type=ptype)


def load_lbl(path):
    with open(path, "rb") as f:
        (N,) = struct.unpack("<i", f.read(4))
        hdr = struct.unpack("<9d", f.read(72))
        nd = struct.unpack("<2i", f.read(8))
        arrays = {}
        for name in ("d2_drop1_p", "d2_drop1_m", "d2_tot1_p", "d2_tot1_m",
                     "d2_cum3_p", "d2_cum3_m", "d2_fixed_p", "d2_fixed_m"):
            arrays[name] = np.frombuffer(f.read(8 * N), dtype=np.float64).copy()
    return dict(
        N=N, u0=hdr[0], P0=hdr[1], G_init=hdr[2],
        gd1_p=hdr[3], ds1_p=hdr[4], du1_p=hdr[5],
        gd1_m=hdr[6], ds1_m=hdr[7], du1_m=hdr[8],
        nd_p=nd[0], nd_m=nd[1], **arrays,
    )


def estimate_r1_from_gr(cfg):
    """First peak r_1 of g(r) from unloaded coordinates ONLY (no species/radii)."""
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
    bins = np.linspace(0.45 * a0, 1.85 * a0, 71)
    hist, edges = np.histogram(rs, bins=bins)
    rc = 0.5 * (edges[:-1] + edges[1:])
    gr = hist / (rc + 1e-12)
    mask = (rc >= 0.55 * a0) & (rc <= 1.35 * a0)
    # Smooth slightly with [0.25, 0.5, 0.25]
    gr_s = np.convolve(gr, [0.25, 0.5, 0.25], mode="same")
    ipk = int(np.argmax(np.where(mask, gr_s, -1.0)))
    r1 = rc[ipk]
    if 0 < ipk < len(rc) - 1:
        y0, y1, y2 = gr_s[ipk - 1], gr_s[ipk], gr_s[ipk + 1]
        den = (y0 - 2 * y1 + y2)
        if abs(den) > 1e-12:
            r1 = rc[ipk] + 0.5 * (y0 - y2) / den * (rc[1] - rc[0])
    return float(np.clip(r1, 0.55 * a0, 1.35 * a0))


def polygon_props(verts, cx0, cy0):
    """Exact shoelace area, perimeter, centroid, and inertia eigenvalues of CCW polygon."""
    x = verts[:, 0] - cx0
    y = verts[:, 1] - cy0
    x1 = np.roll(x, -1)
    y1 = np.roll(y, -1)
    cross = x * y1 - x1 * y
    A2 = float(np.sum(cross))
    A = 0.5 * abs(A2)
    if A < 1e-14 or len(verts) < 3:
        return 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    if A2 < 0:
        x, y, x1, y1, cross = x[::-1], y[::-1], np.roll(x[::-1], -1), np.roll(y[::-1], -1), -cross[::-1]
        A2 = -A2
    ex = x1 - x; ey = y1 - y
    P = float(np.sum(np.hypot(ex, ey)))
    cx = float(np.sum((x + x1) * cross) / (3.0 * A2))
    cy = float(np.sum((y + y1) * cross) / (3.0 * A2))
    # Polygon second moments about origin -> shift to centroid
    Ixx_o = float(np.sum((y * y + y * y1 + y1 * y1) * cross) / (6.0 * A2))
    Iyy_o = float(np.sum((x * x + x * x1 + x1 * x1) * cross) / (6.0 * A2))
    Ixy_o = -float(np.sum((x * y1 + 2 * x * y + 2 * x1 * y1 + x1 * y) * cross) / (12.0 * A2))
    # Note: covariance of polygon area around centroid (C_xx = <dx^2>, C_yy = <dy^2>, C_xy = <dx dy>)
    Cxx = Iyy_o - cx * cx
    Cyy = Ixx_o - cy * cy
    Cxy = -Ixy_o - cx * cy
    tr = Cxx + Cyy
    diff = Cxx - Cyy
    rad = np.hypot(diff, 2.0 * Cxy)
    aniso = float(rad / max(tr, 1e-14))
    # Shear-aligned component: sin(2*theta) * aniso = 2*Cxy / tr!
    aniso_xy = float(2.0 * Cxy / max(tr, 1e-14))
    return A, P, cx, cy, aniso, aniso_xy


def extract_features_cfg(cfg, scale_mode="r1", include_rad_aware=True, fixed_r1=None):
    """Extract purely static geometric descriptors for all N particles in one config.

    Returns DataFrame (N rows) with metadata column prefixes indicating feature family:
      vor_*, rad_*, boo_*, topo_*, ori_*, cg_*, raw_motif_*, aware_*
    """
    N, L = cfg["N"], cfg["L"]
    x = cfg["x"] % L
    y = cfg["y"] % L
    a0 = L / np.sqrt(N)
    r1_est = fixed_r1 if fixed_r1 is not None else estimate_r1_from_gr(cfg)
    rscl = 1.0 if scale_mode == "raw" else r1_est

    # 3x3 periodic Voronoi tessellation (central copy at indices 0..N-1)
    xs, ys, ids = [], [], []
    for ox in (0.0, -L, L):
        for oy in (0.0, -L, L):
            xs.append(x + ox); ys.append(y + oy); ids.append(np.arange(N))
    pts9 = np.column_stack([np.concatenate(xs), np.concatenate(ys)])
    ids9 = np.concatenate(ids)
    vor = Voronoi(pts9)

    # Gather ridges incident on central copy 0..N-1
    nbrs = [[] for _ in range(N)]        # (j_orig, dx, dy, dist, edge_len)
    tri_radii = [[] for _ in range(N)]   # empty-circle circumradii around particle i
    for (p1, p2), (v1, v2) in zip(vor.ridge_points, vor.ridge_vertices):
        if p1 >= N and p2 >= N:
            continue
        if v1 < 0 or v2 < 0:
            continue
        el = float(np.hypot(vor.vertices[v1, 0] - vor.vertices[v2, 0],
                            vor.vertices[v1, 1] - vor.vertices[v2, 1]))
        if p1 < N:
            dx = pts9[p2, 0] - pts9[p1, 0]
            dy = pts9[p2, 1] - pts9[p1, 1]
            d = float(np.hypot(dx, dy))
            nbrs[p1].append((int(ids9[p2]), dx, dy, d, el))
        if p2 < N:
            dx = pts9[p1, 0] - pts9[p2, 0]
            dy = pts9[p1, 1] - pts9[p2, 1]
            d = float(np.hypot(dx, dy))
            nbrs[p2].append((int(ids9[p1]), dx, dy, d, el))

    mean_A = (L * L) / N
    vor_area = np.zeros(N)
    vor_circ = np.zeros(N)
    vor_z = np.zeros(N)
    vor_edge_cv = np.zeros(N)
    vor_edge_min = np.zeros(N)
    vor_edge_max = np.zeros(N)
    vor_cent_off = np.zeros(N)
    vor_max_vr = np.zeros(N)
    vor_min_vr = np.zeros(N)
    vor_vr_cv = np.zeros(N)
    vor_aniso = np.zeros(N)
    ori_vor_xy = np.zeros(N)

    # Bond-orientational & angular features
    psi_k = {k: np.zeros(N, dtype=np.complex128) for k in (2, 4, 5, 6, 7, 8, 10, 12)}
    boo_max_dth = np.zeros(N)
    boo_std_dth = np.zeros(N)
    boo_ang_ent = np.zeros(N)
    boo_Q_mag = np.zeros(N)
    ori_Q_xy = np.zeros(N)
    ori_sin4 = np.zeros(N)
    ori_cos4 = np.zeros(N)
    ori_sin2 = np.zeros(N)
    ori_cos2 = np.zeros(N)

    # Delaunay / alpha-complex persistence & triangle frustration
    topo_alpha_maxR = np.zeros(N)
    topo_alpha_minR = np.zeros(N)
    topo_alpha_pers_max = np.zeros(N)
    topo_alpha_pers_mean = np.zeros(N)
    topo_alpha_aspect = np.zeros(N)
    topo_tri_min_ang = np.zeros(N)
    topo_tri_max_ang = np.zeros(N)
    topo_tri_obtuse = np.zeros(N)
    topo_bond_cv = np.zeros(N)
    topo_bond_skew = np.zeros(N)
    aware_theta = np.zeros(N)  # radius-aware Tong-Tanaka steric mismatch baseline

    for i in range(N):
        reg = vor.regions[vor.point_region[i]]
        verts = vor.vertices[reg]
        # Order vertices CCW about (x[i], y[i])
        ang_v = np.arctan2(verts[:, 1] - y[i], verts[:, 0] - x[i])
        ord_v = np.argsort(ang_v)
        verts = verts[ord_v]
        A, P, cx, cy, aniso, aniso_xy = polygon_props(verts, x[i], y[i])
        vor_area[i] = A / mean_A
        vor_circ[i] = (4.0 * np.pi * A / (P * P)) if P > 1e-12 else 0.0
        vor_cent_off[i] = np.hypot(cx, cy) / np.sqrt(max(A, 1e-14))
        vor_aniso[i] = aniso
        ori_vor_xy[i] = aniso_xy

        vrs = np.hypot(verts[:, 0] - x[i], verts[:, 1] - y[i]) / rscl
        vor_max_vr[i] = float(np.max(vrs))
        vor_min_vr[i] = float(np.min(vrs))
        vor_vr_cv[i] = float(np.std(vrs) / max(np.mean(vrs), 1e-12))

        nb = nbrs[i]
        z = len(nb)
        vor_z[i] = z
        if z < 3:
            continue
        j_ids = np.array([t[0] for t in nb])
        dxs = np.array([t[1] for t in nb])
        dys = np.array([t[2] for t in nb])
        ds = np.array([t[3] for t in nb])
        els = np.array([t[4] for t in nb])
        el_m = float(np.mean(els)) + 1e-12
        vor_edge_cv[i] = float(np.std(els) / el_m)
        vor_edge_min[i] = float(np.min(els) / el_m)
        vor_edge_max[i] = float(np.max(els) / el_m)

        angs = np.arctan2(dys, dxs)
        ws = els / float(np.sum(els))
        for k in psi_k:
            psi_k[k][i] = np.sum(ws * np.exp(1j * k * angs))
        ori_sin4[i] = float(np.imag(psi_k[4][i]))
        ori_cos4[i] = float(np.real(psi_k[4][i]))
        ori_sin2[i] = float(np.imag(psi_k[2][i]))
        ori_cos2[i] = float(np.real(psi_k[2][i]))

        # Angular gaps (sorted neighbors)
        ao = np.argsort(angs)
        asort = angs[ao]
        dth = np.diff(np.append(asort, asort[0] + 2.0 * np.pi))
        boo_max_dth[i] = float(np.max(dth))
        boo_std_dth[i] = float(np.std(dth))
        p_a = np.clip(dth / (2.0 * np.pi), 1e-12, 1.0)
        boo_ang_ent[i] = float(-np.sum(p_a * np.log(p_a)))

        # Bond fabric tensor Q
        ux, uy = dxs / ds, dys / ds
        Qxx = float(np.mean(ux * ux) - 0.5)
        Qxy = float(np.mean(ux * uy))
        boo_Q_mag[i] = float(np.hypot(Qxx, Qxy))
        ori_Q_xy[i] = Qxy

        # Bond length stats (dimensionless)
        dm = float(np.mean(ds)) + 1e-12
        dstd = float(np.std(ds))
        topo_bond_cv[i] = dstd / dm
        topo_bond_skew[i] = float(np.mean(((ds - dm) / max(dstd, 1e-12)) ** 3))

        # Alpha-complex void persistence around particle i (exact Delaunay circumradii = vrs!)
        topo_alpha_maxR[i] = float(np.max(vrs))
        topo_alpha_minR[i] = float(np.min(vrs))
        min_edge_r = float(np.min(ds) / (2.0 * rscl))
        max_edge_r = float(np.max(ds) / (2.0 * rscl))
        topo_alpha_pers_max[i] = float(np.max(vrs) - min_edge_r)
        topo_alpha_pers_mean[i] = float(np.mean(vrs) - 0.5 * (float(np.mean(ds)) / rscl))
        topo_alpha_aspect[i] = float(np.max(vrs) / max(float(np.mean(ds)) / rscl, 1e-12))

        # Incident Delaunay triangles (consecutive pairs of CCW-sorted Voronoi neighbors)
        # Note: neighbor j_a and j_b form a triangle with i!
        dx_s, dy_s, d_s = dxs[ao], dys[ao], ds[ao]
        min_a, max_a, n_obt = np.pi, 0.0, 0
        th_c_sum = 0.0
        for t in range(z):
            t2 = (t + 1) % z
            a_len = d_s[t]; b_len = d_s[t2]
            c_dx = dx_s[t2] - dx_s[t]; c_dy = dy_s[t2] - dy_s[t]
            c_len = float(np.hypot(c_dx, c_dy))
            # Angles via law of cosines
            ca = np.clip((b_len**2 + c_len**2 - a_len**2) / max(2 * b_len * c_len, 1e-12), -1.0, 1.0)
            cb = np.clip((a_len**2 + c_len**2 - b_len**2) / max(2 * a_len * c_len, 1e-12), -1.0, 1.0)
            cc = np.clip((a_len**2 + b_len**2 - c_len**2) / max(2 * a_len * b_len, 1e-12), -1.0, 1.0)
            ang_i = float(np.arccos(cc))
            ang_j = float(np.arccos(ca))
            ang_k = float(np.arccos(cb))
            hi = max(ang_i, ang_j, ang_k)
            lo = min(ang_i, ang_j, ang_k)
            if lo < min_a: min_a = lo
            if hi > max_a: max_a = hi
            if hi > 0.5 * np.pi: n_obt += 1
            if include_rad_aware:
                # Tong-Tanaka steric mismatch angle |theta_jk - theta_jk^contact|
                si = cfg["sigma"][i]
                sj = cfg["sigma"][j_ids[ao[t]]]
                sk = cfg["sigma"][j_ids[ao[t2]]]
                d1c = 0.5 * (si + sj); d2c = 0.5 * (si + sk); d3c = 0.5 * (sj + sk)
                cc_id = np.clip((d1c**2 + d2c**2 - d3c**2) / max(2 * d1c * d2c, 1e-12), -1.0, 1.0)
                th_c_sum += abs(ang_i - float(np.arccos(cc_id)))
        topo_tri_min_ang[i] = min_a
        topo_tri_max_ang[i] = max_a
        topo_tri_obtuse[i] = n_obt / z
        if include_rad_aware:
            aware_theta[i] = th_c_sum / z

    # Neighbor hexatic coherence & Voronoi mismatches
    boo_q6_coh = np.zeros(N)
    boo_psi6_diff = np.zeros(N)
    topo_nbr_area_diff = np.zeros(N)
    topo_nbr_z_diff = np.zeros(N)
    abs6 = np.abs(psi_k[6])
    for i in range(N):
        nb = nbrs[i]
        if not nb: continue
        js = np.array([t[0] for t in nb])
        boo_q6_coh[i] = float(np.mean(np.real(psi_k[6][i] * np.conj(psi_k[6][js]))))
        boo_psi6_diff[i] = float(abs6[i] - np.mean(abs6[js]))
        topo_nbr_area_diff[i] = float(abs(vor_area[i] - np.mean(vor_area[js])))
        topo_nbr_z_diff[i] = float(vor_z[i] - np.mean(vor_z[js]))

    # Radial symmetry functions G_m^R and ranked NN distances (computed with periodic KDTree)
    pts = np.column_stack([x, y])
    tree = cKDTree(pts, boxsize=L)
    mus = np.array([0.75, 0.85, 0.95, 1.05, 1.15, 1.25, 1.40, 1.60, 1.85, 2.15, 2.45])
    w_g = 0.08
    rmax_rad = 2.75 * rscl
    dists_k, idxs_k = tree.query(pts, k=min(40, N), distance_upper_bound=max(rmax_rad, 3.0 * a0))
    # Remove self (column 0)
    dists_k = dists_k[:, 1:]
    idxs_k = idxs_k[:, 1:]
    rad_cols = {}
    dr = dists_k / rscl
    finite = np.isfinite(dr) & (dr < 2.70)
    for m, mu in enumerate(mus):
        val = np.where(finite, np.exp(-((dr - mu) ** 2) / (2.0 * w_g * w_g)), 0.0)
        rad_cols[f"rad_G{m:02d}"] = val.sum(axis=1)
    # Ranked nearest-neighbor distances (1st, 3rd, 5th, 6th, 7th, 12th)
    for rk in (1, 3, 5, 6, 7, 12):
        rad_cols[f"rad_d{rk}"] = np.where(np.isfinite(dr[:, rk - 1]), dr[:, rk - 1], 2.5)
    rad_cols["rad_gap67"] = rad_cols["rad_d7"] - rad_cols["rad_d6"]
    rad_cols["rad_gap16"] = rad_cols["rad_d6"] - rad_cols["rad_d1"]
    rad_cols["rad_local_n15"] = np.sum(finite & (dr < 1.5), axis=1).astype(np.float64)
    rad_cols["rad_local_n25"] = np.sum(finite & (dr < 2.5), axis=1).astype(np.float64)

    feats = {
        "vor_area": vor_area,
        "vor_log_area": np.log(np.maximum(vor_area, 1e-6)),
        "vor_circ": vor_circ,
        "vor_z": vor_z,
        "vor_edge_cv": vor_edge_cv,
        "vor_edge_min": vor_edge_min,
        "vor_edge_max": vor_edge_max,
        "vor_cent_off": vor_cent_off,
        "vor_max_vr": vor_max_vr,
        "vor_min_vr": vor_min_vr,
        "vor_vr_cv": vor_vr_cv,
        "vor_aniso": vor_aniso,
        "boo_psi4": np.abs(psi_k[4]),
        "boo_psi5": np.abs(psi_k[5]),
        "boo_psi6": abs6,
        "boo_psi7": np.abs(psi_k[7]),
        "boo_psi8": np.abs(psi_k[8]),
        "boo_psi10": np.abs(psi_k[10]),
        "boo_psi12": np.abs(psi_k[12]),
        "boo_q6_coh": boo_q6_coh,
        "boo_psi6_diff": boo_psi6_diff,
        "boo_max_dth": boo_max_dth,
        "boo_std_dth": boo_std_dth,
        "boo_ang_ent": boo_ang_ent,
        "boo_Q_mag": boo_Q_mag,
        "topo_alpha_maxR": topo_alpha_maxR,
        "topo_alpha_minR": topo_alpha_minR,
        "topo_alpha_pers_max": topo_alpha_pers_max,
        "topo_alpha_pers_mean": topo_alpha_pers_mean,
        "topo_alpha_aspect": topo_alpha_aspect,
        "topo_tri_min_ang": topo_tri_min_ang,
        "topo_tri_max_ang": topo_tri_max_ang,
        "topo_tri_obtuse": topo_tri_obtuse,
        "topo_bond_cv": topo_bond_cv,
        "topo_bond_skew": topo_bond_skew,
        "topo_nbr_area_diff": topo_nbr_area_diff,
        "topo_nbr_z_diff": topo_nbr_z_diff,
        "ori_vor_xy": ori_vor_xy,
        "ori_Q_xy": ori_Q_xy,
        "ori_sin4": ori_sin4,
        "ori_cos4": ori_cos4,
        "ori_sin2": ori_sin2,
        "ori_cos2": ori_cos2,
    }
    feats.update(rad_cols)
    if include_rad_aware:
        feats["aware_theta"] = aware_theta
        feats["aware_sigma_norm"] = cfg["sigma"] / float(np.mean(cfg["sigma"]))

    # Coarse-grained (Gaussian r_cg = 1.2 * rscl) versions of core isotropic geometric scalars
    cg_keys = [
        "vor_log_area", "vor_circ", "vor_cent_off", "vor_max_vr", "vor_aniso",
        "boo_psi6", "boo_psi5", "boo_q6_coh", "boo_max_dth", "boo_Q_mag",
        "topo_alpha_pers_max", "topo_tri_obtuse", "rad_d6", "topo_bond_cv",
    ]
    if include_rad_aware:
        cg_keys.append("aware_theta")
    # Build sparse Gaussian kernel matrix from dists_k/idxs_k (fast vectorized!)
    l_cg = 1.2 * rscl
    mask_cg = np.isfinite(dists_k) & (dists_k < 2.6 * rscl)
    w_cg = np.where(mask_cg, np.exp(-(dists_k ** 2) / (2.0 * l_cg * l_cg)), 0.0)
    w_sum = 1.0 + w_cg.sum(axis=1)  # self weight = 1.0
    idxs_safe = np.where(mask_cg, idxs_k, 0)
    for k in cg_keys:
        arr = feats[k]
        nbr_sum = (w_cg * arr[idxs_safe]).sum(axis=1)
        prefix = "aware_cg_" if k.startswith("aware_") else "cg_"
        feats[prefix + k] = (arr + nbr_sum) / w_sum

    df = pd.DataFrame(feats)
    df["r1_est"] = r1_est
    return df


def load_glass_dataset(datadir, name, scale_mode="r1", max_cfgs=999):
    cpaths = sorted(glob.glob(os.path.join(datadir, "c*.cfg")),
                    key=lambda p: int(os.path.basename(p)[1:-4]))[:max_cfgs]
    dfs = []
    meta_rows = []
    t0 = time.time()
    for cp in cpaths:
        cid = int(os.path.basename(cp)[1:-4])
        cfg = load_cfg(cp)
        lbl = load_lbl(cp[:-4] + ".lbl")
        df = extract_features_cfg(cfg, scale_mode=scale_mode, include_rad_aware=True)
        df["cfg_id"] = cid
        df["glass"] = name
        df["pid"] = np.arange(cfg["N"])
        df["d2_drop1_p"] = lbl["d2_drop1_p"]
        df["d2_drop1_m"] = lbl["d2_drop1_m"]
        df["d2_tot1_p"] = lbl["d2_tot1_p"]
        df["d2_tot1_m"] = lbl["d2_tot1_m"]
        df["d2_cum3_p"] = lbl["d2_cum3_p"]
        df["d2_cum3_m"] = lbl["d2_cum3_m"]
        df["d2_fixed_p"] = lbl["d2_fixed_p"]
        df["d2_fixed_m"] = lbl["d2_fixed_m"]
        # Isotropic early propensity (mean of +gamma and -gamma normalized per config)
        p_n = lbl["d2_drop1_p"] / max(np.median(lbl["d2_drop1_p"]), 1e-18)
        m_n = lbl["d2_drop1_m"] / max(np.median(lbl["d2_drop1_m"]), 1e-18)
        df["y_drop1_iso"] = np.log1p(0.5 * (p_n + m_n))
        p3 = lbl["d2_cum3_p"] / max(np.median(lbl["d2_cum3_p"]), 1e-18)
        m3 = lbl["d2_cum3_m"] / max(np.median(lbl["d2_cum3_m"]), 1e-18)
        df["y_cum3_iso"] = np.log1p(0.5 * (p3 + m3))
        pf = lbl["d2_fixed_p"] / max(np.median(lbl["d2_fixed_p"]), 1e-18)
        mf = lbl["d2_fixed_m"] / max(np.median(lbl["d2_fixed_m"]), 1e-18)
        df["y_fixed_iso"] = np.log1p(0.5 * (pf + mf))
        df["y_drop1_p"] = np.log1p(p_n)
        df["y_drop1_m"] = np.log1p(m_n)
        # Binary top-5% / top-10% labels defined strictly within each config (ranking plasticity propensity!)
        for tgt in ("y_drop1_iso", "y_cum3_iso", "y_fixed_iso", "y_drop1_p", "y_drop1_m"):
            df[tgt + "_top5"] = (df[tgt] >= np.quantile(df[tgt], 0.95)).astype(int)
            df[tgt + "_top10"] = (df[tgt] >= np.quantile(df[tgt], 0.90)).astype(int)
        dfs.append(df)
        meta_rows.append(dict(
            glass=name, cfg_id=cid, N=cfg["N"], L=cfg["L"], r1=df["r1_est"].iloc[0],
            u0=lbl["u0"], P0=lbl["P0"], G_init=lbl["G_init"],
            gd1_p=lbl["gd1_p"], nd_p=lbl["nd_p"], gd1_m=lbl["gd1_m"], nd_m=lbl["nd_m"],
        ))
    full = pd.concat(dfs, ignore_index=True)
    print(f"  [{name}|{scale_mode}] {len(cpaths)} cfgs, {len(full)} particles, r1={full['r1_est'].mean():.4f}, "
          f"dt={time.time()-t0:.1f}s")
    return full, pd.DataFrame(meta_rows)


def boot_metrics(df_eval, scores, tgt_col, n_boot=500, seed=0):
    """Config-level bootstrap CIs for ROC-AUC, precision@5%, and Spearman rho."""
    rng = np.random.default_rng(seed)
    y_bin = df_eval[tgt_col + "_top5"].values
    y_cont = df_eval[tgt_col].values
    auc = float(roc_auc_score(y_bin, scores))
    rho = float(spearmanr(y_cont, scores).statistic)
    k5 = max(1, int(0.05 * len(scores)))
    top_idx = np.argsort(-scores)[:k5]
    p5 = float(y_bin[top_idx].mean())
    # Config-level bootstrap
    cfgs = df_eval["cfg_id"].values
    uniq = np.unique(cfgs)
    idx_by_cfg = [np.where(cfgs == c)[0] for c in uniq]
    aucs, rhos, p5s = [], [], []
    for _ in range(n_boot):
        pick = rng.integers(0, len(uniq), size=len(uniq))
        ii = np.concatenate([idx_by_cfg[p] for p in pick])
        yb = y_bin[ii]; sc = scores[ii]
        if yb.min() == yb.max():
            continue
        aucs.append(roc_auc_score(yb, sc))
        rhos.append(spearmanr(y_cont[ii], sc).statistic)
        kk = max(1, int(0.05 * len(sc)))
        p5s.append(yb[np.argsort(-sc)[:kk]].mean())
    return dict(
        auc=auc, auc_lo=float(np.quantile(aucs, 0.025)), auc_hi=float(np.quantile(aucs, 0.975)),
        rho=rho, rho_lo=float(np.quantile(rhos, 0.025)), rho_hi=float(np.quantile(rhos, 0.975)),
        p5=p5, p5_lo=float(np.quantile(p5s, 0.025)), p5_hi=float(np.quantile(p5s, 0.975)),
    )


def get_feature_sets(df):
    cols = [c for c in df.columns if any(c.startswith(p) for p in ("vor_", "rad_", "boo_", "topo_", "cg_"))]
    f_iso_all = cols
    f_iso_nocg = [c for c in cols if not c.startswith("cg_")]
    f_vor = [c for c in cols if c.startswith("vor_")]
    f_rad = [c for c in cols if c.startswith("rad_")]
    f_boo = [c for c in cols if c.startswith("boo_")]
    f_topo = [c for c in cols if c.startswith("topo_")]
    f_cg = [c for c in cols if c.startswith("cg_")]
    f_ori = [c for c in df.columns if c.startswith("ori_")]
    f_aware = f_iso_all + [c for c in df.columns if c.startswith("aware_")]
    return dict(
        iso_all=f_iso_all, iso_nocg=f_iso_nocg,
        vor=f_vor, rad=f_rad, boo=f_boo, topo=f_topo, cg=f_cg,
        ori_plus_iso=f_iso_all + f_ori, aware_all=f_aware,
        motif_psi6=["boo_psi6"], motif_area=["vor_log_area"], motif_z=["vor_z"],
        motif_theta=["aware_cg_aware_theta"] if "aware_cg_aware_theta" in df.columns else ["aware_theta"],
    )


def fit_predict(Xtr, ytr, Xte, model_type="logreg", z_adapt=False):
    sc_tr = StandardScaler().fit(Xtr)
    Xtr_s = np.clip(sc_tr.transform(Xtr), -8, 8)
    if z_adapt:
        # Unsupervised per-glass static standardization (uses NO target labels!)
        sc_te = StandardScaler().fit(Xte)
        Xte_s = np.clip(sc_te.transform(Xte), -8, 8)
    else:
        Xte_s = np.clip(sc_tr.transform(Xte), -8, 8)
    if model_type == "logreg":
        clf = LogisticRegression(C=0.3, max_iter=1000, class_weight="balanced")
        clf.fit(Xtr_s, ytr)
        return clf.predict_proba(Xte_s)[:, 1]
    elif model_type == "gbm":
        clf = HistGradientBoostingClassifier(max_depth=4, max_iter=150, learning_rate=0.06,
                                             min_samples_leaf=80, random_state=42)
        clf.fit(Xtr_s, ytr)
        return clf.predict_proba(Xte_s)[:, 1]
    elif model_type == "mlp":
        clf = MLPClassifier(hidden_layer_sizes=(32, 16), alpha=0.5, max_iter=200,
                            early_stopping=True, random_state=42)
        clf.fit(Xtr_s, ytr)
        return clf.predict_proba(Xte_s)[:, 1]
    elif model_type == "ridge":
        reg = Ridge(alpha=50.0)
        reg.fit(Xtr_s, ytr)
        return reg.predict(Xte_s)
    raise ValueError(model_type)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--specs", nargs="+", required=True, help="name:path entries")
    ap.add_argument("--outprefix", required=True)
    ap.add_argument("--tgt", default="y_cum3_iso")
    ap.add_argument("--max_cfgs", type=int, default=999)
    args = ap.parse_args()

    entries = [s.split(":", 1) for s in args.specs]
    # Load r1-scaled datasets (primary) + raw datasets (scaling ablation)
    data_r1, metas = {}, []
    data_raw = {}
    for name, path in entries:
        df_r1, m = load_glass_dataset(path, name, scale_mode="r1", max_cfgs=args.max_cfgs)
        data_r1[name] = df_r1
        metas.append(m)
        df_raw, _ = load_glass_dataset(path, name, scale_mode="raw", max_cfgs=args.max_cfgs)
        data_raw[name] = df_raw
    pd.concat(metas, ignore_index=True).to_csv(args.outprefix + "_meta.csv", index=False)
    names = [n for n, _ in entries]
    fsets = get_feature_sets(data_r1[names[0]])
    tgt = args.tgt

    # Strict 70/30 config-level split inside each glass
    splits = {}
    for n in names:
        cids = np.sort(data_r1[n]["cfg_id"].unique())
        rng = np.random.default_rng(101)
        perm = rng.permutation(cids)
        ntr = max(2, int(0.7 * len(cids)))
        splits[n] = (set(perm[:ntr]), set(perm[ntr:]))

    # 1) Full cross-glass transfer matrix (within-glass CV ceiling on diagonal, zero-shot off-diagonal)
    xfer_rows = []
    for model_type in ("logreg", "gbm", "mlp"):
        for scale_label, dmap, z_ad in (("raw", data_raw, False), ("r1", data_r1, False), ("r1_z", data_r1, True)):
            if model_type != "logreg" and scale_label != "r1":
                continue
            fcols = fsets["iso_all"]
            for src in names:
                df_s = dmap[src]
                tr_mask = df_s["cfg_id"].isin(splits[src][0])
                Xtr = df_s.loc[tr_mask, fcols].values
                ytr = df_s.loc[tr_mask, tgt + "_top5"].values
                # Train once on src train split
                sc_tr = StandardScaler().fit(Xtr)
                Xtr_s = np.clip(sc_tr.transform(Xtr), -8, 8)
                if model_type == "logreg":
                    clf = LogisticRegression(C=0.3, max_iter=1000, class_weight="balanced").fit(Xtr_s, ytr)
                elif model_type == "gbm":
                    clf = HistGradientBoostingClassifier(max_depth=4, max_iter=150, learning_rate=0.06,
                                                         min_samples_leaf=80, random_state=42).fit(Xtr_s, ytr)
                else:
                    clf = MLPClassifier(hidden_layer_sizes=(32, 16), alpha=0.5, max_iter=200,
                                        early_stopping=True, random_state=42).fit(Xtr_s, ytr)
                for dst in names:
                    df_d = dmap[dst]
                    # On diagonal evaluate strictly on held-out test configs; off-diagonal evaluate on held-out test configs too (or all!)
                    te_df = df_d[df_d["cfg_id"].isin(splits[dst][1])].copy()
                    Xte = te_df[fcols].values
                    if z_ad and dst != src:
                        Xte_s = np.clip(StandardScaler().fit_transform(Xte), -8, 8)
                    else:
                        Xte_s = np.clip(sc_tr.transform(Xte), -8, 8)
                    scores = clf.predict_proba(Xte_s)[:, 1]
                    bm = boot_metrics(te_df, scores, tgt, n_boot=400, seed=7)
                    xfer_rows.append(dict(
                        model=model_type, scaling=scale_label, target=tgt,
                        src=src, dst=dst, same=(src == dst), **bm
                    ))
    pd.DataFrame(xfer_rows).to_csv(args.outprefix + "_transfer_matrix.csv", index=False)

    # 2) Target sensitivity (drop1_iso, cum3_iso, fixed_iso, drop1_p) using r1 + logreg
    tgt_rows = []
    for tname in ("y_drop1_iso", "y_cum3_iso", "y_fixed_iso", "y_drop1_p"):
        fcols = fsets["iso_all"]
        for src in names:
            df_s = data_r1[src]
            tr_m = df_s["cfg_id"].isin(splits[src][0])
            Xtr = df_s.loc[tr_m, fcols].values
            ytr = df_s.loc[tr_m, tname + "_top5"].values
            for dst in names:
                df_d = data_r1[dst]
                te_df = df_d[df_d["cfg_id"].isin(splits[dst][1])].copy()
                scores = fit_predict(Xtr, ytr, te_df[fcols].values, "logreg", False)
                bm = boot_metrics(te_df, scores, tname, n_boot=250, seed=11)
                tgt_rows.append(dict(target=tname, src=src, dst=dst, same=(src == dst), **bm))
    pd.DataFrame(tgt_rows).to_csv(args.outprefix + "_targets.csv", index=False)

    # 3) Feature-group ablation + motif baselines + radius-aware comparison (r1 + r1_z, logreg)
    abl_rows = []
    for fkey, fcols in fsets.items():
        if fkey in ("ori_plus_iso",):
            continue
        for src in names:
            df_s = data_r1[src]
            tr_m = df_s["cfg_id"].isin(splits[src][0])
            Xtr = df_s.loc[tr_m, fcols].values
            ytr = df_s.loc[tr_m, tgt + "_top5"].values
            for dst in names:
                df_d = data_r1[dst]
                te_df = df_d[df_d["cfg_id"].isin(splits[dst][1])].copy()
                scores = fit_predict(Xtr, ytr, te_df[fcols].values, "logreg", False)
                bm = boot_metrics(te_df, scores, tgt, n_boot=200, seed=19)
                abl_rows.append(dict(fset=fkey, n_feat=len(fcols), src=src, dst=dst, same=(src == dst), **bm))
    pd.DataFrame(abl_rows).to_csv(args.outprefix + "_ablation.csv", index=False)

    # 4) Orientation-dependent sign-flip test (train on +gamma_xy, test on +gamma_xy vs -gamma_xy)
    ori_rows = []
    for src in names:
        df_s = data_r1[src]
        tr_m = df_s["cfg_id"].isin(splits[src][0])
        for fkey in ("iso_all", "ori_plus_iso"):
            fcols = fsets[fkey]
            Xtr = df_s.loc[tr_m, fcols].values
            ytr = df_s.loc[tr_m, "y_drop1_p_top5"].values
            for dst in names:
                df_d = data_r1[dst]
                te_df = df_d[df_d["cfg_id"].isin(splits[dst][1])].copy()
                scores = fit_predict(Xtr, ytr, te_df[fcols].values, "logreg", False)
                for ev_t in ("y_drop1_p", "y_drop1_m"):
                    bm = boot_metrics(te_df, scores, ev_t, n_boot=200, seed=23)
                    ori_rows.append(dict(fset=fkey, src=src, dst=dst, eval_dir=ev_t, **bm))
    pd.DataFrame(ori_rows).to_csv(args.outprefix + "_orientation.csv", index=False)

    # 5) Single-feature cross-glass correlation rankings (which geometric scalars transfer universally?)
    sf_rows = []
    for f in fsets["iso_all"] + ["aware_theta", "aware_cg_aware_theta"]:
        if f not in data_r1[names[0]].columns:
            continue
        row = dict(feature=f)
        rhos = []
        for n in names:
            df_n = data_r1[n]
            r = float(spearmanr(df_n[f].values, df_n[tgt].values).statistic)
            row[f"rho_{n}"] = r
            rhos.append(r)
        row["min_abs_rho"] = float(min(abs(x) for x in rhos))
        row["same_sign"] = int(all(x > 0 for x in rhos) or all(x < 0 for x in rhos))
        row["mean_signed_rho"] = float(np.mean(rhos))
        sf_rows.append(row)
    pd.DataFrame(sf_rows).sort_values("min_abs_rho", ascending=False).to_csv(
        args.outprefix + "_single_features.csv", index=False
    )

    # 6) Training sample-count convergence (train on k configs of src=names[0], test on dst held-out)
    conv_rows = []
    src0 = names[0]
    tr_cids = np.array(sorted(splits[src0][0]))
    fcols = fsets["iso_all"]
    for k_cfg in [5, 10, 20, 40, 60, len(tr_cids)]:
        if k_cfg > len(tr_cids):
            continue
        sub_cids = set(tr_cids[:k_cfg])
        df_s = data_r1[src0]
        tr_m = df_s["cfg_id"].isin(sub_cids)
        Xtr = df_s.loc[tr_m, fcols].values
        ytr = df_s.loc[tr_m, tgt + "_top5"].values
        for dst in names:
            te_df = data_r1[dst][data_r1[dst]["cfg_id"].isin(splits[dst][1])].copy()
            scores = fit_predict(Xtr, ytr, te_df[fcols].values, "logreg", False)
            auc = float(roc_auc_score(te_df[tgt + "_top5"].values, scores))
            rho = float(spearmanr(te_df[tgt].values, scores).statistic)
            conv_rows.append(dict(src=src0, n_train_cfg=k_cfg, dst=dst, auc=auc, rho=rho))
    pd.DataFrame(conv_rows).to_csv(args.outprefix + "_train_conv.csv", index=False)

    print(f"All PC-001857 evaluations saved to {args.outprefix}_*.csv")


if __name__ == "__main__":
    main()
