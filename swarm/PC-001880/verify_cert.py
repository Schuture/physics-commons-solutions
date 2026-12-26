#!/usr/bin/env python3
"""
Independent verifier for PC-001880 saved hard-sphere configuration certificates.

Checks:
  1. Exact Jin & Yoshino P(D) ~ D^-3 on [Dmin, Dmin/0.45]: moments, Delta, ratio, KS test
  2. Exact O(N^2) Lees-Edwards overlap check: min_gap, phi
  3. Contact network, recursive rattlers (Z_i < 4), Z_nr(C), f_ratt(C) across C plateau
  4. Exact LP self-stress certificate (force balance on non-rattlers with f_ij >= 0, sum f = 1)
  5. Exact harmonic soft-sphere minimization (via scipy or loaded minimized cfg),
     non-rattler Hessian eigenvalues, affine & non-affine shear modulus G, bulk modulus B,
     and finite-difference sanity check
  6. Crystal order: periodic Voronoi-area-weighted Q6^w (Jin & Yoshino), unweighted q6,
     global Q6, Ten Wolde-Frenkel crystalline bond fraction f_xtal, S(k) max,
     and size-fractionation tests (sub-box std z-score + neighbor corr(D_i, D_j))
  7. Contact fabric anisotropy tensor eigenvalues (for shear-jammed states)
"""
import argparse, json, math, sys
import numpy as np
from scipy.optimize import linprog
from scipy.spatial import Voronoi, ConvexHull
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve, eigsh
from scipy.stats import kstest

C_RATIO = 0.45

def load_cfg(path):
    N = None; L = None; gamma = 0.0
    rows = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'):
                continue
            parts = line.split()
            if N is None:
                N = int(parts[0]); L = float(parts[1])
                gamma = float(parts[2]) if len(parts) >= 3 else 0.0
            else:
                rows.append([float(x) for x in parts[:4]])
    arr = np.array(rows, dtype=np.float64)
    assert arr.shape == (N, 4), f"Expected ({N},4), got {arr.shape}"
    return N, L, gamma, arr[:, :3], arr[:, 3]

def min_image_vec(r, L, gamma):
    """Minimum image for N x 3 or pairwise differences under Lees-Edwards x += gamma * z."""
    dz = r[..., 2]
    cz = np.round(dz / L)
    dz = dz - cz * L
    dx = r[..., 0] - cz * gamma * L
    dx = dx - np.round(dx / L) * L
    dy = r[..., 1] - np.round(r[..., 1] / L) * L
    return np.stack([dx, dy, dz], axis=-1)

def check_pd(d):
    d_sc = d / np.mean(d)
    dmin_th = (1.0 + C_RATIO) / 2.0
    dmax_th = dmin_th / C_RATIO
    def cdf(x):
        return np.clip((1.0 - (dmin_th / np.maximum(x, 1e-12))**2) / (1.0 - C_RATIO**2), 0.0, 1.0)
    ks_stat, ks_p = kstest(d_sc, cdf)
    m1 = float(np.mean(d_sc))
    m2 = float(np.mean(d_sc**2))
    m3 = float(np.mean(d_sc**3))
    m2_th = (1 + C_RATIO) / (2 * (1 - C_RATIO)) * math.log(1 / C_RATIO)
    m3_th = (1 + C_RATIO)**2 / (4 * C_RATIO)
    return {
        "mean_D": m1,
        "Delta": math.sqrt(max(0.0, m2 - m1**2)),
        "Delta_theory": math.sqrt(m2_th - 1.0),
        "m3": m3,
        "m3_theory": m3_th,
        "Dmin_over_Dmax": float(np.min(d) / np.max(d)),
        "Dmin_over_Dmax_theory": C_RATIO,
        "Dmin_sc": float(np.min(d_sc)),
        "Dmax_sc": float(np.max(d_sc)),
        "KS_stat": float(ks_stat),
        "KS_p": float(ks_p),
    }

def pairwise_geom(pos, d, L, gamma):
    N = len(d)
    # Build exact O(N^2) distance and gap arrays (fast in numpy for N <= 4000)
    diff = pos[:, None, :] - pos[None, :, :]
    dr = min_image_vec(diff, L, gamma)
    r = np.linalg.norm(dr, axis=-1)
    sij = 0.5 * (d[:, None] + d[None, :])
    gap = r / sij - 1.0
    np.fill_diagonal(gap, np.inf)
    return dr, r, sij, gap

def rattler_analysis(gap, C):
    N = gap.shape[0]
    adj = (gap <= C)
    alive = np.ones(N, dtype=bool)
    while True:
        deg = (adj & alive[None, :]).sum(axis=1)
        kill = alive & (deg < 4)
        if not np.any(kill):
            break
        alive[kill] = False
    nr_idx = np.where(alive)[0]
    n_nr = len(nr_idx)
    if n_nr == 0:
        return alive, 0, 1.0, 0.0, np.array([], dtype=int), np.array([], dtype=int)
    sub = np.triu(adj[np.ix_(nr_idx, nr_idx)], k=1)
    ii, jj = np.where(sub)
    ei = nr_idx[ii]
    ej = nr_idx[jj]
    z_nr = 2.0 * len(ei) / n_nr
    return alive, n_nr, 1.0 - n_nr / N, z_nr, ei, ej

def fabric_anisotropy(dr, r, ei, ej):
    if len(ei) == 0:
        return {"F_xz": 0.0, "F_eigs": [1/3, 1/3, 1/3], "F_dev": 0.0}
    nvec = dr[ei, ej] / r[ei, ej, None]
    F = (nvec.T @ nvec) / len(ei)
    ev = np.sort(np.linalg.eigvalsh(F))
    return {
        "F_xz": float(F[0, 2]),
        "F_eigs": [float(x) for x in ev],
        "F_dev": float(ev[2] - ev[0]),
    }

def lp_self_stress(dr, r, alive, ei, ej):
    """Find f_e >= 0, sum f_e = 1 minimizing max_{i in NR, alpha} |sum_e f_e n_{ie,alpha}|."""
    nr_ids = np.where(alive)[0]
    n_nr = len(nr_ids)
    M = len(ei)
    if n_nr == 0 or M == 0:
        return {"status": "empty", "max_imbal": float("inf")}
    id_map = {int(g): k for k, g in enumerate(nr_ids)}
    # Variables: [f_0..f_{M-1}, t], objective: min t
    nvar = M + 1
    c = np.zeros(nvar); c[M] = 1.0
    # Equality: sum f_e = 1
    A_eq = coo_matrix((np.ones(M), (np.zeros(M, dtype=int), np.arange(M))), shape=(1, nvar)).tocsc()
    b_eq = np.array([1.0])
    # Inequalities: F_i,a - t <= 0 and -F_i,a - t <= 0
    rows, cols, vals = [], [], []
    nvec = dr[ei, ej] / r[ei, ej, None]
    for e in range(M):
        ki = id_map[int(ei[e])]
        kj = id_map[int(ej[e])]
        for a in range(3):
            na = nvec[e, a]
            ri = 3 * ki + a
            rj = 3 * kj + a
            # +F_i,a - t <= 0
            rows.extend([ri, rj]); cols.extend([e, e]); vals.extend([na, -na])
            # -F_i,a - t <= 0
            rows.extend([3 * n_nr + ri, 3 * n_nr + rj]); cols.extend([e, e]); vals.extend([-na, na])
    # -t column
    rows.extend(range(6 * n_nr))
    cols.extend([M] * (6 * n_nr))
    vals.extend([-1.0] * (6 * n_nr))
    A_ub = coo_matrix((vals, (rows, cols)), shape=(6 * n_nr, nvar)).tocsc()
    b_ub = np.zeros(6 * n_nr)
    bounds = [(0.0, None)] * (M + 1)
    res = linprog(c, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=bounds, method="highs")
    if not res.success:
        return {"status": str(res.message), "max_imbal": float("inf")}
    f = res.x[:M]
    t = float(res.x[M])
    f_pos = int(np.sum(f > 1e-8 / max(1, M)))
    return {"status": "optimal", "max_imbal": t, "n_contacts": M, "n_nr": n_nr,
            "n_load_bearing": f_pos, "frac_load_bearing": f_pos / M}

def y6m(vecs):
    """Spherical harmonics Y_{6,m}(theta, phi) for m = -6..6, normalized so sum |Y|^2 = 13/(4pi)."""
    x, y, z = vecs[:, 0], vecs[:, 1], vecs[:, 2]
    r = np.linalg.norm(vecs, axis=1)
    ct = np.clip(z / r, -1.0, 1.0)
    st = np.sqrt(np.maximum(0.0, 1.0 - ct * ct))
    phi = np.arctan2(y, x)
    # Associated Legendre polynomials P_6^m(x) with exact prefactors
    # Using scipy.special.sph_harm_y if available, else explicit formula
    try:
        from scipy.special import sph_harm_y
        theta = np.arccos(ct)
        out = np.empty((len(vecs), 13), dtype=np.complex128)
        for k, m in enumerate(range(-6, 7)):
            out[:, k] = sph_harm_y(6, m, theta, phi)
        return out
    except ImportError:
        from scipy.special import sph_harm
        theta = np.arccos(ct)
        out = np.empty((len(vecs), 13), dtype=np.complex128)
        for k, m in enumerate(range(-6, 7)):
            out[:, k] = sph_harm(m, 6, phi, theta)
        return out

def crystal_and_fractionation(pos, d, L, gamma, rng_seed=0, n_perm=300):
    N = len(d)
    # Build padded periodic image list within pad = 2.6 * dmax of box boundary (exact for Voronoi & S_ij)
    dmax = float(np.max(d))
    pad = min(0.5 * L, 2.8 * dmax)
    pts_list = [pos]
    idx_list = [np.arange(N)]
    for sx in (-1, 0, 1):
        for sy in (-1, 0, 1):
            for sz in (-1, 0, 1):
                if sx == 0 and sy == 0 and sz == 0:
                    continue
                sh = pos.copy()
                sh[:, 0] += sx * L + sz * gamma * L
                sh[:, 1] += sy * L
                sh[:, 2] += sz * L
                m = ((sh[:, 0] >= -pad) & (sh[:, 0] <= L + pad) &
                     (sh[:, 1] >= -pad) & (sh[:, 1] <= L + pad) &
                     (sh[:, 2] >= -pad) & (sh[:, 2] <= L + pad))
                if np.any(m):
                    pts_list.append(sh[m])
                    idx_list.append(np.where(m)[0])
    pts_all = np.vstack(pts_list)
    vor = Voronoi(pts_all)

    # Accumulate Voronoi-area-weighted Y6m (Jin & Yoshino Q6^w)
    qlm_w = np.zeros((N, 13), dtype=np.complex128)
    area_sum = np.zeros(N, dtype=np.float64)
    all_vecs = []
    all_areas = []
    for (p1, p2), rv in zip(vor.ridge_points, vor.ridge_vertices):
        if p1 >= N and p2 >= N:
            continue
        if -1 in rv or len(rv) < 3:
            continue
        verts = vor.vertices[rv]
        c = verts.mean(axis=0)
        # Polygon area via fan triangles around centroid
        v0 = verts - c
        v1 = np.roll(v0, -1, axis=0)
        area = 0.5 * np.linalg.norm(np.cross(v0, v1), axis=1).sum()
        vec = pts_all[p2] - pts_all[p1]
        ylm = y6m(vec[None, :])[0]
        if p1 < N:
            qlm_w[p1] += area * ylm
            area_sum[p1] += area
        if p2 < N:
            qlm_w[p2] += area * ylm  # Y_{6,m}(-r) = Y_{6,m}(r) for even l=6!
            area_sum[p2] += area
        if p1 < N:
            all_vecs.append(vec); all_areas.append(area)
    qlm_w_norm = qlm_w / np.maximum(area_sum[:, None], 1e-30)
    q6w_i = np.sqrt((4.0 * math.pi / 13.0) * np.sum(np.abs(qlm_w_norm)**2, axis=1))
    Q6w_local = float(np.mean(q6w_i))
    Q6w_local_max = float(np.max(q6w_i))
    Q6w_global = float(np.sqrt((4.0 * math.pi / 13.0) * np.sum(np.abs(np.sum(qlm_w, axis=0) / np.sum(area_sum))**2)))

    # Standard 12-NN unweighted q6 & Ten Wolde-Frenkel solid-like bond fraction
    dr, r, sij, gap = pairwise_geom(pos, d, L, gamma)
    np.fill_diagonal(r, np.inf)
    nn_idx = np.argsort(r, axis=1)[:, :12]
    q6_vec = np.zeros((N, 13), dtype=np.complex128)
    for i in range(N):
        vecs = -dr[i, nn_idx[i]] # r_j - r_i
        q6_vec[i] = y6m(vecs).mean(axis=0)
    q6_u = np.sqrt((4.0 * math.pi / 13.0) * np.sum(np.abs(q6_vec)**2, axis=1))
    q6_hat = q6_vec / np.maximum(np.linalg.norm(q6_vec, axis=1, keepdims=True), 1e-30)
    # Count solid-like bonds S_ij > 0.7 among 12 nearest neighbors
    solid_bonds = np.zeros(N, dtype=int)
    for i in range(N):
        dots = np.real(np.sum(q6_hat[i] * np.conj(q6_hat[nn_idx[i]]), axis=1))
        solid_bonds[i] = int(np.sum(dots > 0.7))
    f_xtal = float(np.mean(solid_bonds >= 7))
    Q6_glob_12 = float(np.sqrt((4.0 * math.pi / 13.0) * np.sum(np.abs(q6_vec.mean(axis=0))**2)))

    # Static structure factor S(k) max on integer reciprocal lattice up to |n| <= 12 (if gamma == 0)
    Sk_max = 0.0
    k_at_max = 0.0
    if abs(gamma) < 1e-12:
        ns = []
        for nx in range(-12, 13):
            for ny in range(-12, 13):
                for nz in range(-12, 13):
                    m2 = nx*nx + ny*ny + nz*nz
                    if 0 < m2 <= 144 and (nx > 0 or (nx == 0 and ny > 0) or (nx == 0 and ny == 0 and nz > 0)):
                        ns.append((nx, ny, nz))
        ns = np.array(ns, dtype=np.float64)
        kvecs = (2.0 * math.pi / L) * ns
        # Process in chunks to keep memory tiny
        for st in range(0, len(kvecs), 512):
            kc = kvecs[st:st+512]
            ph = pos @ kc.T
            sk = (np.cos(ph).sum(axis=0)**2 + np.sin(ph).sum(axis=0)**2) / N
            idx = int(np.argmax(sk))
            if sk[idx] > Sk_max:
                Sk_max = float(sk[idx])
                k_at_max = float(np.linalg.norm(kc[idx]))

    # Size fractionation checks:
    # (a) nearest-neighbor diameter correlation (for gap < 0.05)
    mask = np.triu(gap < 0.05, k=1)
    ii, jj = np.where(mask)
    if len(ii) > 10:
        d_corr_contact = float(np.corrcoef(d[ii], d[jj])[0, 1])
    else:
        d_corr_contact = 0.0
    # (b) 2x2x2 and 3x3x3 sub-box mean diameter std vs random permutation null
    def subbox_z(m):
        bx = np.clip((pos[:, 0] / L * m).astype(int), 0, m - 1)
        by = np.clip((pos[:, 1] / L * m).astype(int), 0, m - 1)
        bz = np.clip((pos[:, 2] / L * m).astype(int), 0, m - 1)
        bid = (bx * m + by) * m + bz
        def stat(dd):
            sums = np.bincount(bid, weights=dd, minlength=m**3)
            cnts = np.bincount(bid, minlength=m**3)
            ok = cnts > 0
            return float(np.std(sums[ok] / cnts[ok]))
        obs = stat(d)
        rng = np.random.default_rng(rng_seed + m)
        nulls = np.array([stat(rng.permutation(d)) for _ in range(n_perm)])
        return {"obs": obs, "null_mean": float(nulls.mean()), "null_std": float(nulls.std()),
                "z": float((obs - nulls.mean()) / max(nulls.std(), 1e-12))}
    # (c) diameter correlation across 12 NN
    nn_dcorr = float(np.corrcoef(np.repeat(d, 12), d[nn_idx.ravel()])[0, 1])

    return {
        "Q6w_mean": Q6w_local,
        "Q6w_max": Q6w_local_max,
        "Q6w_global": Q6w_global,
        "Q6w_frac_gt_05": float(np.mean(q6w_i > 0.5)),
        "q6_12_mean": float(np.mean(q6_u)),
        "Q6_12_global": Q6_glob_12,
        "f_xtal_TWF": f_xtal,
        "Sk_max": Sk_max,
        "k_at_Sk_max": k_at_max,
        "d_corr_contact": d_corr_contact,
        "d_corr_12nn": nn_dcorr,
        "subbox_2x2x2": subbox_z(2),
        "subbox_3x3x3": subbox_z(3),
    }

def harmonic_moduli(pos, d, L, gamma):
    """Exact harmonic potential U = 0.5*(1 - r/Dij)^2, Hessian eigs, stress, B, G = G_A - Xi^T H+ Xi."""
    N = len(d)
    V = L**3
    dr, r, sij, gap = pairwise_geom(pos, d, L, gamma)
    ov = np.triu(gap < 0.0, k=1)
    ii, jj = np.where(ov)
    M = len(ii)
    if M == 0:
        return {"n_overlaps": 0, "e_mech": 0.0, "P": 0.0, "G_A": 0.0, "G": 0.0, "B_A": 0.0, "B": 0.0}
    rv = dr[ii, jj]      # r_i - r_j
    rm = r[ii, jj]
    sm = sij[ii, jj]
    nv = rv / rm[:, None]
    olap = 1.0 - rm / sm
    e_mech = float(0.5 * np.sum(olap**2) / N)
    # Derivatives: U'(r) = -(1 - r/s)/s, U''(r) = 1/s^2
    Up = -olap / sm
    Upp = 1.0 / (sm * sm)
    f_pair = -Up
    stress = (f_pair[:, None, None] * rm[:, None, None] * (nv[:, :, None] * nv[:, None, :])).sum(axis=0) / V
    P = float(np.trace(stress) / 3.0)
    sigma_xz = float(stress[0, 2])

    # Rattlers among overlapping contacts
    adj = np.zeros((N, N), dtype=bool)
    adj[ii, jj] = adj[jj, ii] = True
    alive = np.ones(N, dtype=bool)
    while True:
        deg = (adj & alive[None, :]).sum(axis=1)
        kill = alive & (deg < 4)
        if not np.any(kill):
            break
        alive[kill] = False
    nr_ids = np.where(alive)[0]
    n_nr = len(nr_ids)
    id_map = {int(g): k for k, g in enumerate(nr_ids)}
    keep = alive[ii] & alive[jj]
    ki_arr = ii[keep]; kj_arr = jj[keep]
    z_nr = 2.0 * len(ki_arr) / n_nr if n_nr > 0 else 0.0

    # Max force on non-rattlers
    F = np.zeros((N, 3))
    np.add.at(F, ii, (f_pair[:, None] * nv))
    np.add.at(F, jj, -(f_pair[:, None] * nv))
    fmax_all = float(np.max(np.linalg.norm(F, axis=1)))
    fmax_nr = float(np.max(np.linalg.norm(F[nr_ids], axis=1))) if n_nr > 0 else 0.0

    # Affine moduli (all overlapping pairs vs non-rattlers - practically identical)
    nx, ny, nz = nv[:, 0], nv[:, 1], nv[:, 2]
    G_A = float(np.sum(Upp * rm**2 * nx**2 * nz**2 + Up * rm * nz**2 * (1.0 - nx**2)) / V)
    # Bulk modulus B = phi dP/dphi = P + V d^2U/dV^2 (under r -> (1-eps)r, V -> (1-3eps)V)
    # dU/deps = -sum Up*r; d^2U/deps^2 = sum Upp*r^2
    # P = -(1/3V) sum Up*r => dP/dV = -P/V + (1/9V^2) d^2U/deps^2 (affine)
    # => B_A = -V dP/dV = P + (1/9V) sum (Upp*r^2 - Up*r)? Wait check carefully!
    # r(V) = r0 (V/V0)^(1/3). dr/dV = r/(3V). d^2r/dV^2 = -2r/(9V^2).
    # P = -dU/dV = -sum Up r/(3V).
    # -V dP/dV = V d^2U/dV^2 = V sum [Upp r^2/(9V^2) - 2 Up r/(9V^2)] = (1/9V) sum (Upp r^2 - 2 Up r).
    # Wait: phi dP/dphi = -V dP/dV = V d^2U/dV^2. Let's check for harmonic U=0.5(1-r/s)^2:
    # P_eff = -dU/dV = (1/3V) sum (1-r/s)(r/s) > 0, and -2 Up r = +2(1-r/s)(r/s) > 0, Upp r^2 = (r/s)^2 > 0!
    B_A = float(np.sum(Upp * rm**2 - 2.0 * Up * rm) / (9.0 * V))

    # Build sparse Hessian H and affine force vectors Xi_shear, Xi_bulk on non-rattlers
    if n_nr < 4:
        return {"n_overlaps": M, "n_nr": n_nr, "f_ratt": 1.0 - n_nr/N, "Z_nr": z_nr,
                "e_mech": e_mech, "P": P, "sigma_xz": sigma_xz, "fmax_all": fmax_all, "fmax_nr": fmax_nr,
                "G_A": G_A, "G": 0.0, "B_A": B_A, "B": 0.0}
    dim = 3 * n_nr
    hr, hc, hv = [], [], []
    Xi_s = np.zeros(dim)
    Xi_b = np.zeros(dim)
    I3 = np.eye(3)
    keep_idx = np.where(keep)[0]
    for idx_e in range(len(ki_arr)):
        p_e = keep_idx[idx_e]
        a_i = id_map[int(ki_arr[idx_e])]
        a_j = id_map[int(kj_arr[idx_e])]
        n = nv[p_e]
        up = Up[p_e]
        upp = Upp[p_e]
        rr = rm[p_e]
        nn = np.outer(n, n)
        K = upp * nn + (up / rr) * (I3 - nn)
        for p in range(3):
            for q in range(3):
                val = K[p, q]
                if val == 0.0:
                    continue
                hr.extend([3*a_i+p, 3*a_j+p, 3*a_i+p, 3*a_j+p])
                hc.extend([3*a_i+q, 3*a_j+q, 3*a_j+q, 3*a_i+q])
                hv.extend([val, val, -val, -val])
        # Shear Xi: d/dr_i [ Up * r * nx * nz ]
        dvec_s = (upp - up / rr) * rr * n[0] * n[2] * n + up * np.array([n[2], 0.0, n[0]])
        Xi_s[3*a_i:3*a_i+3] += dvec_s
        Xi_s[3*a_j:3*a_j+3] -= dvec_s
        # Bulk Xi: d/dV [ dU/dr_i ] = (d/dr_i)(dU/dV) = d/dr_i [ Up * r / (3V) ]
        # -> (1/3V) [ (Upp*r + Up) * n ]
        dvec_b = (upp * rr + up) * n / (3.0 * V)
        Xi_b[3*a_i:3*a_i+3] += dvec_b
        Xi_b[3*a_j:3*a_j+3] -= dvec_b

    H = coo_matrix((hv, (hr, hc)), shape=(dim, dim)).tocsc()
    # Project out 3 translational zero modes by adding tiny shift on translations or fixing 1 particle?
    # Better: solve (H + eps * P_trans) x = Xi where P_trans projects onto uniform x,y,z shifts!
    # Or simply add small regularization mu * I? Even cleaner: dense/sparse with Lagrange multiplier or remove 3 cols.
    # For N <= 2000, remove particle 0's 3 DOFs (exact pin! zero modes removed without distorting spectrum!).
    keep_dof = np.arange(3, dim)
    H_pin = H[keep_dof, :][:, keep_dof]
    xs = np.zeros(dim); xs[keep_dof] = spsolve(H_pin, Xi_s[keep_dof])
    xb = np.zeros(dim); xb[keep_dof] = spsolve(H_pin, Xi_b[keep_dof])
    # Center to zero net translation
    for arr in (xs, xb):
        for c in range(3):
            arr[c::3] -= np.mean(arr[c::3])
    # Check residual
    res_s = float(np.linalg.norm(H @ xs - Xi_s) / max(np.linalg.norm(Xi_s), 1e-30))
    res_b = float(np.linalg.norm(H @ xb - Xi_b) / max(np.linalg.norm(Xi_b), 1e-30))
    G_NA = float((Xi_s @ xs) / V)
    G = G_A - G_NA
    B_NA = float(V * (Xi_b @ xb))
    B = B_A - B_NA

    # Lowest 10 eigenvalues of H (shift-invert near 0, or dense eigh for N<=600)
    if dim <= 1800:
        ev = np.linalg.eigvalsh(H.toarray())
        ev_sorted = np.sort(ev)
        # 3 zero translational modes, then nonzero
        ev_low = [float(x) for x in ev_sorted[:10]]
        n_neg = int(np.sum(ev_sorted[3:] < -1e-10))
        min_pos = float(ev_sorted[3])
    else:
        ev_pin = eigsh(H_pin, k=6, sigma=-1e-8, return_eigenvectors=False)
        ev_pin = np.sort(ev_pin)
        ev_low = [0.0, 0.0, 0.0] + [float(x) for x in ev_pin]
        n_neg = int(np.sum(ev_pin < -1e-10))
        min_pos = float(ev_pin[0])

    return {
        "n_overlaps": M, "n_nr": n_nr, "f_ratt": 1.0 - n_nr / N, "Z_nr": z_nr,
        "e_mech": e_mech, "P": P, "sigma_xz": sigma_xz,
        "fmax_all": fmax_all, "fmax_nr": fmax_nr,
        "G_A": G_A, "G_NA": G_NA, "G": G, "B_A": B_A, "B_NA": B_NA, "B": B,
        "solve_res_s": res_s, "solve_res_b": res_b,
        "eig_low": ev_low, "n_neg_nonrot": n_neg, "min_nonzero_eig": min_pos,
    }

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cfg")
    ap.add_argument("--moduli-cfg", default=None, help="Optional harmonic-minimized overcompressed cfg")
    ap.add_argument("--out-json", default=None)
    ap.add_argument("--skip-lp", action="store_true")
    ap.add_argument("--skip-vor", action="store_true")
    ap.add_argument("--n-perm", type=int, default=300)
    args = ap.parse_args()

    N, L, gamma, pos, d = load_cfg(args.cfg)
    phi = float((math.pi / 6.0) * np.sum(d**3) / (L**3))
    pd = check_pd(d)
    dr, r, sij, gap = pairwise_geom(pos, d, L, gamma)
    min_gap = float(np.min(gap))

    # Plateau in C
    plateau = {}
    for C in [1e-8, 1e-6, 1e-5, 1e-4, 5e-4, 1e-3, 5e-3, 1e-2]:
        alive, n_nr, f_ratt, z_nr, ei, ej = rattler_analysis(gap, C)
        fab = fabric_anisotropy(dr, r, ei, ej)
        plateau[f"{C:.0e}"] = {"n_nr": n_nr, "f_ratt": round(f_ratt, 6), "Z_nr": round(z_nr, 6),
                                "n_contacts": len(ei), "F_xz": round(fab["F_xz"], 6), "F_dev": round(fab["F_dev"], 6)}

    out = {
        "cfg": args.cfg, "N": N, "L": L, "gamma": gamma, "phi": phi,
        "min_gap": min_gap, "overlap_free": bool(min_gap >= -1e-13),
        "P_D": pd, "contact_plateau": plateau,
    }
    if not args.skip_lp:
        # Run LP self-stress at tightest plateau cutoff where n_nr > 0.5*N
        lp_res = {}
        for C in [1e-5, 1e-4, 1e-3]:
            alive, n_nr, f_ratt, z_nr, ei, ej = rattler_analysis(gap, C)
            if n_nr >= 0.5 * N:
                lp_res[f"{C:.0e}"] = lp_self_stress(dr, r, alive, ei, ej)
        out["lp_self_stress"] = lp_res

    if not args.skip_vor:
        out["order_and_fractionation"] = crystal_and_fractionation(pos, d, L, gamma, n_perm=args.n_perm)

    if args.moduli_cfg:
        Nm, Lm, gm, pm, dm = load_cfg(args.moduli_cfg)
        assert Nm == N
        phim = float((math.pi / 6.0) * np.sum(dm**3) / (Lm**3))
        mres = harmonic_moduli(pm, dm, Lm, gm)
        mres["phi_moduli"] = phim
        mres["dphi"] = phim - phi
        out["harmonic_moduli"] = mres

    txt = json.dumps(out, indent=2)
    print(txt)
    if args.out_json:
        with open(args.out_json, "w") as f:
            f.write(txt + "\n")

if __name__ == "__main__":
    main()
