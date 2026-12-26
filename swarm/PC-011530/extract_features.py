#!/usr/bin/env python3
"""
extract_features.py - Compute strictly single-inherent-structure (single-IS)
particle features and baseline scores from one glass configuration (r_A, sig, L).

Uses ZERO knowledge of any partner minimum, saddle, transition path, or MD trajectory.
Pure CPU, single-threaded (OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1).
"""
import os, sys, struct, time, glob, argparse
import numpy as np
from scipy.linalg import eigh

XC = 1.25
EPS_NA = 0.2
XC2 = XC * XC
XC12 = XC ** 12
C0 = -28.0 / XC12
C2 =  48.0 / (XC12 * XC2)
C4 = -21.0 / (XC12 * XC2 * XC2)


def load_is_bin(path):
    with open(path, "rb") as f:
        N = struct.unpack("<i", f.read(4))[0]
        L, E = struct.unpack("<dd", f.read(16))
        sig = np.fromfile(f, dtype=np.float64, count=N)
        r = np.fromfile(f, dtype=np.float64, count=3 * N).reshape(N, 3)
    return N, L, E, sig, r


def min_img(d, L):
    return d - L * np.rint(d / L)


def build_contacts_and_energy(r, sig, L):
    """Exact O(N^2) for N<=3000 (takes <15ms vectorized) returning contacting pairs & pair quantities."""
    N = len(sig)
    # Use chunked vectorized pair search to stay <50 MB RAM
    ii, jj, drx, dry, drz, r2s, sijs = [], [], [], [], [], [], []
    bs = 250
    for i0 in range(0, N, bs):
        i1 = min(N, i0 + bs)
        d = r[i0:i1, None, :] - r[None, :, :]
        d -= L * np.rint(d / L)
        r2 = np.sum(d * d, axis=2)
        sa = sig[i0:i1, None]
        sb = sig[None, :]
        sij = 0.5 * (sa + sb) * (1.0 - EPS_NA * np.abs(sa - sb))
        rc2 = (XC * sij) ** 2
        idx_i, idx_j = np.where((r2 < rc2) & (np.arange(N)[None, :] > np.arange(i0, i1)[:, None]))
        gi = idx_i + i0
        gj = idx_j
        ii.append(gi); jj.append(gj)
        drx.append(d[idx_i, idx_j, 0])
        dry.append(d[idx_i, idx_j, 1])
        drz.append(d[idx_i, idx_j, 2])
        r2s.append(r2[idx_i, idx_j])
        sijs.append(sij[idx_i, idx_j])
    i_arr = np.concatenate(ii)
    j_arr = np.concatenate(jj)
    dr = np.stack([np.concatenate(drx), np.concatenate(dry), np.concatenate(drz)], axis=1)
    r2 = np.concatenate(r2s)
    sij = np.concatenate(sijs)
    rmag = np.sqrt(r2)
    x = rmag / sij
    x2 = x * x
    invx2 = 1.0 / x2
    invx6 = invx2 ** 3
    invx12 = invx6 * invx6
    v_pair = invx12 + C0 + C2 * x2 + C4 * x2 * x2
    is2 = 1.0 / (sij * sij)
    dvdx = -12.0 * invx12 / x + 2.0 * C2 * x + 4.0 * C4 * x2 * x
    d2vdx2 = 156.0 * invx12 * invx2 + 2.0 * C2 + 12.0 * C4 * x2
    g = dvdx / (x * sij * sij)     # v'(r)/r
    k = d2vdx2 * is2               # v''(r)
    fmag = np.abs(dvdx) / sij
    ps = np.where(d2vdx2 > 0, np.abs(dvdx) / (x * d2vdx2), 0.0)
    return i_arr, j_arr, dr, rmag, sij, x, float(v_pair.sum()), g, k, fmag, ps


def energy_only(r, i_arr, j_arr, sij, L):
    """Fast energy evaluation using a prebuilt extended neighbor list."""
    dr = r[i_arr] - r[j_arr]
    dr -= L * np.rint(dr / L)
    r2 = np.sum(dr * dr, axis=1)
    rc2 = (XC * sij) ** 2
    m = r2 < rc2
    x2 = r2[m] / (sij[m] ** 2)
    invx2 = 1.0 / x2
    invx6 = invx2 ** 3
    return float(np.sum(invx6 * invx6 + C0 + C2 * x2 + C4 * x2 * x2))


def extended_pairs(r, sig, L, skin=0.6):
    N = len(sig)
    ii, jj, sijs = [], [], []
    bs = 250
    for i0 in range(0, N, bs):
        i1 = min(N, i0 + bs)
        d = r[i0:i1, None, :] - r[None, :, :]
        d -= L * np.rint(d / L)
        r2 = np.sum(d * d, axis=2)
        sa = sig[i0:i1, None]
        sb = sig[None, :]
        sij = 0.5 * (sa + sb) * (1.0 - EPS_NA * np.abs(sa - sb))
        rl2 = (XC * sij + skin) ** 2
        idx_i, idx_j = np.where((r2 < rl2) & (np.arange(N)[None, :] > np.arange(i0, i1)[:, None]))
        ii.append(idx_i + i0); jj.append(idx_j); sijs.append(sij[idx_i, idx_j])
    return np.concatenate(ii), np.concatenate(jj), np.concatenate(sijs)


def fibonacci_sphere(n_pts=120):
    i = np.arange(n_pts, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * i / n_pts)
    theta = np.pi * (1.0 + 5.0 ** 0.5) * i
    return np.stack([np.sin(phi) * np.cos(theta), np.sin(phi) * np.sin(theta), np.cos(phi)], axis=1)


FIB120 = fibonacci_sphere(120)


def build_hessian(N, i_arr, j_arr, dr, rmag, g, k):
    H = np.zeros((3 * N, 3 * N), dtype=np.float64)
    nhat = dr / rmag[:, None]
    # 3x3 block for each pair: (k - g) n n^T + g I
    blocks = (k - g)[:, None, None] * (nhat[:, :, None] * nhat[:, None, :])
    blocks[:, 0, 0] += g
    blocks[:, 1, 1] += g
    blocks[:, 2, 2] += g
    for a in range(3):
        for b in range(3):
            np.add.at(H, (3 * i_arr + a, 3 * j_arr + b), -blocks[:, a, b])
            np.add.at(H, (3 * j_arr + a, 3 * i_arr + b), -blocks[:, a, b])
            np.add.at(H, (3 * i_arr + a, 3 * i_arr + b),  blocks[:, a, b])
            np.add.at(H, (3 * j_arr + a, 3 * j_arr + b),  blocks[:, a, b])
    return H


def steinhardt_q4_q6_per_particle(N, i_arr, j_arr, dr, rmag):
    """Fast exact q4 and q6 via scipy.special.sph_harm_y (or legendre / sph_harm)."""
    from scipy.special import lpmv
    import math
    nhat = dr / rmag[:, None]
    ct = np.clip(nhat[:, 2], -1.0, 1.0)
    phi = np.arctan2(nhat[:, 1], nhat[:, 0])
    # Symmetry: for pair (i,j), vector j->i is -nhat; (-1)^l = +1 for even l=4,6!
    out = {}
    for l in (4, 6):
        q2 = np.zeros(N, dtype=np.float64)
        deg = np.zeros(N, dtype=np.float64)
        np.add.at(deg, i_arr, 1.0); np.add.at(deg, j_arr, 1.0)
        for m in range(-l, l + 1):
            am = abs(m)
            norm = math.sqrt((2 * l + 1) / (4.0 * math.pi) * math.factorial(l - am) / math.factorial(l + am))
            if m < 0:
                norm *= ((-1) ** am)
            val = norm * lpmv(am, l, ct) * np.exp(1j * m * phi)
            acc = np.zeros(N, dtype=np.complex128)
            np.add.at(acc, i_arr, val)
            np.add.at(acc, j_arr, val)  # (-1)^l = +1 for even l
            q2 += np.abs(acc) ** 2
        q = np.zeros(N, dtype=np.float64)
        ok = deg > 0
        q[ok] = np.sqrt((4.0 * math.pi / (2 * l + 1)) * q2[ok] / (deg[ok] ** 2))
        out[l] = q
    return out[4], out[6]


def compute_is_features(is_path, verify=False):
    t0 = time.time()
    N, L, E_file, sig, r = load_is_bin(is_path)
    i_arr, j_arr, dr, rmag, sij, x, E_pot, g, k, fmag, ps = build_contacts_and_energy(r, sig, L)
    H = build_hessian(N, i_arr, j_arr, dr, rmag, g, k)

    if verify:
        # Check force=0, translation zero modes, and Hessian vs FD of force
        fx = np.zeros((N, 3))
        fv = -(g[:, None] * dr)
        np.add.at(fx, i_arr, fv); np.add.at(fx, j_arr, -fv)
        fmax = np.max(np.abs(fx))
        tx = np.zeros(3 * N); tx[0::3] = 1.0 / np.sqrt(N)
        zerr = np.linalg.norm(H @ tx)
        # FD check on first 10 coords
        h = 1e-6
        herr = 0.0
        for c in range(10):
            rp = r.copy(); rp.ravel()[c] += h
            rm = r.copy(); rm.ravel()[c] -= h
            ia, ja, drp, rmp, _, _, _, gp, _, _, _ = build_contacts_and_energy(rp, sig, L)
            fp = np.zeros((N, 3)); vp = -(gp[:, None] * drp); np.add.at(fp, ia, vp); np.add.at(fp, ja, -vp)
            ia, ja, drm, rmm, _, _, _, gm, _, _, _ = build_contacts_and_energy(rm, sig, L)
            fm = np.zeros((N, 3)); vm = -(gm[:, None] * drm); np.add.at(fm, ia, vm); np.add.at(fm, ja, -vm)
            hcol = -(fp.ravel() - fm.ravel()) / (2 * h)
            err = np.max(np.abs(hcol - H[:, c]))
            if err > herr: herr = err
        print(f"Verify {os.path.basename(is_path)}: |dE|={abs(E_pot-E_file):.2e} fmax={fmax:.2e} zero_mode={zerr:.2e} H_fd_err={herr:.2e}")

    # Iterative rattler removal (z < 4, matching Cang & Wang 2026)
    active = np.ones(N, dtype=bool)
    while True:
        m = active[i_arr] & active[j_arr]
        z_cur = np.zeros(N, dtype=np.int32)
        np.add.at(z_cur, i_arr[m], 1)
        np.add.at(z_cur, j_arr[m], 1)
        drop = active & (z_cur < 4)
        if not np.any(drop):
            break
        active[drop] = False

    bb_idx = np.where(active)[0]
    Nb = len(bb_idx)
    dof = np.concatenate([3 * bb_idx[:, None] + np.arange(3)[None, :]], axis=1).ravel()
    H_bb = H[np.ix_(dof, dof)]

    # Exact full eigendecomposition of backbone Hessian
    evals, evecs = eigh(H_bb, driver="evd")
    # Zero-mode cutoff (first 3 translational modes ~ 0)
    lam_pos_mask = evals > 1e-8
    n_zero = int(np.sum(~lam_pos_mask))
    lam_p = evals[lam_pos_mask]
    V_p = evecs[:, lam_pos_mask]          # (3*Nb, M)
    lam_med = float(np.median(lam_p))
    inv_lam = 1.0 / lam_p

    # Exact participation ratio for every non-zero mode: PR = 1 / sum_i |e_i|^4
    V3 = V_p.reshape(Nb, 3, -1)           # (Nb, 3, M)
    e2_mode = np.sum(V3 * V3, axis=1)     # (Nb, M)
    inv_pr_sum = np.sum(e2_mode * e2_mode, axis=0)
    pr_raw = 1.0 / np.maximum(inv_pr_sum, 1e-30)   # in [1, Nb]
    pr_norm = pr_raw / Nb                          # in [1/Nb, 1] (Khomenko 2021 eq 4)

    # ---- Baseline QLM core scores (multiple standard definitions!) ----
    def scatter_bb(arr):
        out = np.zeros(N, dtype=np.float64)
        out[bb_idx] = arr
        return out

    mask_cw = (lam_p < 0.01 * lam_med) & (pr_raw <= 150.0)
    qlm_sum_cw = scatter_bb(np.sum(e2_mode[:, mask_cw], axis=1)) if np.any(mask_cw) else np.zeros(N)
    qlm_max_cw = scatter_bb(np.max(e2_mode[:, mask_cw], axis=1)) if np.any(mask_cw) else np.zeros(N)

    # KRZ 2021: lowest 30 non-zero modes with PR/N < 0.1
    n_low = min(30, len(lam_p))
    mask_krz = np.zeros(len(lam_p), dtype=bool)
    mask_krz[:n_low] = pr_norm[:n_low] < 0.1
    qlm_sum_krz = scatter_bb(np.sum(e2_mode[:, mask_krz], axis=1)) if np.any(mask_krz) else np.zeros(N)
    qlm_max_krz = scatter_bb(np.max(e2_mode[:, mask_krz], axis=1)) if np.any(mask_krz) else np.zeros(N)

    # Frequency-weighted localized softness (smooth even if strict QLM set is empty!)
    mask_loc_all = pr_norm < 0.1
    qlm_invw2_low = scatter_bb(e2_mode[:, mask_krz] @ inv_lam[mask_krz]) if np.any(mask_krz) else np.zeros(N)
    qlm_sum_all_loc = scatter_bb(np.sum(e2_mode[:, mask_loc_all], axis=1)) if np.any(mask_loc_all) else np.zeros(N)
    qlm_invw2_all_loc = scatter_bb(e2_mode[:, mask_loc_all] @ inv_lam[mask_loc_all]) if np.any(mask_loc_all) else np.zeros(N)
    qlm_cw_count = int(np.sum(mask_cw))
    qlm_krz_count = int(np.sum(mask_krz))

    # Also compute exact localized soft-mode band weighted by intermediate freq (testing KRZ 2021 insight!)
    # Local mean inverse frequency and DW factor across ALL modes:
    dw_bb = e2_mode @ inv_lam                     # tr((H^+)_{ii}) = sum |e_{k,i}|^2 / lam_k
    invw_bb = e2_mode @ np.sqrt(inv_lam)          # sum |e_{k,i}|^2 / omega_k
    loc_lam_bb = e2_mode @ lam_p                  # tr(H_{ii}) check
    # Soft QLM core weighted by exp(-lam / lam_0) (soft continuous cutoff)
    w_qlm_005 = np.where(mask_loc_all, np.exp(-lam_p / (0.05 * lam_med)), 0.0)
    qlm_soft_005 = scatter_bb(e2_mode @ w_qlm_005)
    w_qlm_02 = np.where(mask_loc_all, np.exp(-lam_p / (0.2 * lam_med)), 0.0)
    qlm_soft_02 = scatter_bb(e2_mode @ w_qlm_02)
    # Inverse participation ratio weighted (favors ultra-localized modes at ANY frequency!)
    loc_ipr_bb = e2_mode @ (1.0 / np.maximum(pr_raw, 1.0))

    # ---- Exact Pseudoinverse H^+ (only on backbone) ----
    # G = H^+ = V_p @ diag(1/lam_p) @ V_p.T  (3*Nb, 3*Nb ~ 160 MB)
    Vw = V_p * np.sqrt(inv_lam)[None, :]
    G = Vw @ Vw.T
    del Vw

    # Single-particle Schur complement S_i = (G_ii)^-1 and clamped H_ii
    s1 = np.full(N, np.nan); s2 = np.full(N, np.nan); s3 = np.full(N, np.nan)
    c1 = np.full(N, np.nan); c2 = np.full(N, np.nan); c3 = np.full(N, np.nan)
    evec_s1 = np.zeros((N, 3))
    evec_c1 = np.zeros((N, 3))
    s_eig_all = np.full((N, 3), np.nan)

    for bi, gi in enumerate(bb_idx):
        sl = slice(3 * bi, 3 * bi + 3)
        Gii = G[sl, sl]
        # eigh of 3x3 Gii: largest eigenvalue of Gii is 1/s_min!
        wg, vg = eigh(Gii)
        inv_w = 1.0 / np.maximum(wg, 1e-30)
        # Ascending stiffness s1 <= s2 <= s3
        s1[gi], s2[gi], s3[gi] = inv_w[2], inv_w[1], inv_w[0]
        s_eig_all[gi] = [inv_w[2], inv_w[1], inv_w[0]]
        evec_s1[gi] = vg[:, 2]

        Hii = H_bb[sl, sl]
        wc, vc = eigh(Hii)
        c1[gi], c2[gi], c3[gi] = wc[0], wc[1], wc[2]
        evec_c1[gi] = vc[:, 0]

    # Map global idx -> backbone idx
    g2b = np.full(N, -1, dtype=np.int32)
    g2b[bb_idx] = np.arange(Nb, dtype=np.int32)

    # Elastic moduli estimate (trace of local affine stiffness? We skip full shear modulus here; normalize by medians!)
    s1_med = float(np.nanmedian(s1))
    c1_med = float(np.nanmedian(c1))

    # Build adjacency lists of contacts
    z_all = np.zeros(N, dtype=np.int32)
    z_hard = np.zeros(N, dtype=np.int32)
    nbrs = [[] for _ in range(N)]
    nbr_ps = [[] for _ in range(N)]
    nbr_f = [[] for _ in range(N)]
    nbr_k = [[] for _ in range(N)]
    nbr_x = [[] for _ in range(N)]
    nbr_u = [[] for _ in range(N)]  # unit vector pointing FROM i TO neighbor j
    nhat = dr / rmag[:, None]       # dr = r_i - r_j, so i->j is -nhat
    for p in range(len(i_arr)):
        ii_p, jj_p = int(i_arr[p]), int(j_arr[p])
        z_all[ii_p] += 1; z_all[jj_p] += 1
        if x[p] < 1.1:
            z_hard[ii_p] += 1; z_hard[jj_p] += 1
        nbrs[ii_p].append(jj_p); nbrs[jj_p].append(ii_p)
        nbr_ps[ii_p].append(ps[p]); nbr_ps[jj_p].append(ps[p])
        nbr_f[ii_p].append(fmag[p]); nbr_f[jj_p].append(fmag[p])
        nbr_k[ii_p].append(k[p]); nbr_k[jj_p].append(k[p])
        nbr_x[ii_p].append(x[p]); nbr_x[jj_p].append(x[p])
        nbr_u[ii_p].append(-nhat[p]); nbr_u[jj_p].append(nhat[p])

    # ---- Pair Schur complement S_ij = (G_(i,j))^-1 for every backbone contact! ----
    pair_smin_min = np.full(N, np.nan)
    pair_smin_2nd = np.full(N, np.nan)
    pair_smin_mean = np.full(N, np.nan)
    pair_coop_ratio = np.full(N, np.nan)   # min_j smin(i,j) / s1(i)
    pair_pr_best = np.full(N, np.nan)      # PR in [1,2] of softest pair Schur mode (i,j)
    pair_pr_rel = np.full(N, np.nan)       # best pair mode where both move (min(|wi|,|wj|)/max)
    pair_shear_smin = np.full(N, np.nan)   # min transverse (shear) relative stiffness of pair
    pair_rad_smin = np.full(N, np.nan)     # min radial relative stiffness of pair
    pair_sig_soft = np.full(N, np.nan)     # sigma of partner j realizing min pair stiffness
    pair_best_j = np.full(N, -1, dtype=np.int32)
    pair_best_w = np.zeros((N, 6), dtype=np.float64)
    # Also track pair cooperative stiffness using the *non-self* (antisymmetric/relative) projection!
    pair_rel_smin = np.full(N, np.nan)     # min (v_rel^T S_ij v_rel) for antisymmetric relative motion (i,-j)
    pair_rel_rad = np.full(N, np.nan)      # radial antisymmetric stiffness
    pair_rel_shr = np.full(N, np.nan)      # shear/transverse antisymmetric stiffness
    # Contact-network second-order softness: harmonic/min over contacting backbone neighbors
    nbr_s1_min = np.full(N, np.nan)
    nbr_s1_2nd = np.full(N, np.nan)
    nbr_s1_mean = np.full(N, np.nan)
    nbr_s1_geom = np.full(N, np.nan)
    nbr_c1_min = np.full(N, np.nan)
    nbr_sig_min = np.full(N, np.nan)
    nbr_sig_2nd = np.full(N, np.nan)
    nbr_sig_mean = np.full(N, np.nan)
    ps_med = np.zeros(N); ps_max = np.zeros(N); ps_min = np.zeros(N)
    f_mean = np.zeros(N); f_max = np.zeros(N); k_min_c = np.zeros(N); k_mean_c = np.zeros(N)
    void_cos_min = np.ones(N)
    x_mean_c = np.zeros(N); x_max_c = np.zeros(N)
    # Pair coupling: ||G_ij|| / sqrt(s1_i^-1 * s1_j^-1)
    pair_g_corr_max = np.zeros(N)
    pair_g_corr_mean = np.zeros(N)

    # First compute contact stats + neighbor stats
    for i in range(N):
        if len(nbrs[i]) > 0:
            psa = np.array(nbr_ps[i])
            ps_med[i] = float(np.median(psa))
            ps_max[i] = float(np.max(psa))
            ps_min[i] = float(np.min(psa))
            fa = np.array(nbr_f[i])
            f_mean[i] = float(np.mean(fa))
            f_max[i] = float(np.max(fa))
            ka = np.array(nbr_k[i])
            k_min_c[i] = float(np.min(ka))
            k_mean_c[i] = float(np.mean(ka))
            xa = np.array(nbr_x[i])
            x_mean_c[i] = float(np.mean(xa))
            x_max_c[i] = float(np.max(xa))
            U = np.array(nbr_u[i])  # (z, 3)
            void_cos_min[i] = float(np.min(np.max(FIB120 @ U.T, axis=1)))
            nsig = np.sort(sig[nbrs[i]])
            nbr_sig_min[i] = nsig[0]
            nbr_sig_2nd[i] = nsig[1] if len(nsig) >= 2 else nsig[0]
            nbr_sig_mean[i] = float(np.mean(nsig))
            nb_bb = [j for j in nbrs[i] if active[j]]
            if nb_bb:
                ns1 = np.sort(s1[nb_bb])
                nbr_s1_min[i] = ns1[0]
                nbr_s1_2nd[i] = ns1[1] if len(ns1) >= 2 else ns1[0]
                nbr_s1_mean[i] = float(np.mean(ns1))
                nbr_s1_geom[i] = float(np.exp(np.mean(np.log(np.maximum(ns1, 1e-30)))))
                nbr_c1_min[i] = float(np.min(c1[nb_bb]))

    # Exact 6x6 pair Schur complement across all backbone contacts
    # Vectorized batch eigh on (M, 6, 6) takes < 0.05s instead of ~4s Python loop!
    m_bb = active[i_arr] & active[j_arr]
    bb_pairs = np.where(m_bb)[0]
    p_svals = [[] for _ in range(N)]
    p_rels = [[] for _ in range(N)]
    p_rads = [[] for _ in range(N)]
    p_shrs = [[] for _ in range(N)]
    p_corrs = [[] for _ in range(N)]
    p_best_val = np.full(N, np.inf)
    p_best_pr = np.full(N, np.nan)
    p_best_relm = np.full(N, np.nan)
    p_best_sig = np.full(N, np.nan)

    npb = len(bb_pairs)
    gi_b = i_arr[bb_pairs]
    gj_b = j_arr[bb_pairs]
    bi_b = g2b[gi_b]
    bj_b = g2b[gj_b]
    G4 = G.reshape(Nb, 3, Nb, 3)
    G6_all = np.empty((npb, 6, 6), dtype=np.float64)
    G6_all[:, :3, :3] = G4[bi_b, :, bi_b, :]
    G6_all[:, 3:, 3:] = G4[bj_b, :, bj_b, :]
    G6_all[:, :3, 3:] = G4[bi_b, :, bj_b, :]
    G6_all[:, 3:, :3] = G4[bj_b, :, bi_b, :]
    w6_all, v6_all = np.linalg.eigh(G6_all)           # (npb, 6), (npb, 6, 6)
    smin_p_all = 1.0 / np.maximum(w6_all[:, 5], 1e-30)
    wmax_all = v6_all[:, :, 5]                        # (npb, 6)
    n1_all = np.sum(wmax_all[:, :3] ** 2, axis=1)
    n2_all = np.sum(wmax_all[:, 3:] ** 2, axis=1)
    p_pr_all = (n1_all + n2_all) ** 2 / np.maximum(n1_all ** 2 + n2_all ** 2, 1e-30)
    p_ratio_all = np.sqrt(np.minimum(n1_all, n2_all) / np.maximum(np.maximum(n1_all, n2_all), 1e-30))
    # Batched S6 = v6 @ diag(1/w6) @ v6^T -> Srel = 0.5*(S00 + S11 - S01 - S10)
    inv_w6 = 1.0 / np.maximum(w6_all, 1e-30)
    S6_all = np.einsum("pij,pj,pkj->pik", v6_all, inv_w6, v6_all)
    Srel_all = 0.5 * (S6_all[:, :3, :3] + S6_all[:, 3:, 3:] - S6_all[:, :3, 3:] - S6_all[:, 3:, :3])
    srel_min_all = np.linalg.eigvalsh(Srel_all)[:, 0]
    nh_b = nhat[bb_pairs]                             # (npb, 3)
    srad_all = np.einsum("pi,pij,pj->p", nh_b, Srel_all, nh_b)
    # Transverse plane minimum eigenvalue: trace(Srel) - srad = l1 + l2, compute exact 2x2
    ref = np.where(np.abs(nh_b[:, :1]) < 0.8, np.array([1.0, 0.0, 0.0]), np.array([0.0, 1.0, 0.0]))
    t1 = np.cross(nh_b, ref); t1 /= np.linalg.norm(t1, axis=1, keepdims=True)
    t2 = np.cross(nh_b, t1)
    a11 = np.einsum("pi,pij,pj->p", t1, Srel_all, t1)
    a22 = np.einsum("pi,pij,pj->p", t2, Srel_all, t2)
    a12 = np.einsum("pi,pij,pj->p", t1, Srel_all, t2)
    sshr_all = 0.5 * (a11 + a22) - np.sqrt(np.maximum(0.25 * (a11 - a22) ** 2 + a12 ** 2, 0.0))
    # Frobenius/spectral norm of G_ij
    gij_norm = np.linalg.norm(G6_all[:, :3, 3:], axis=(1, 2))
    corr_all = gij_norm / np.sqrt(np.maximum((1.0 / s1[gi_b]) * (1.0 / s1[gj_b]), 1e-30))
    # Precompute f6 = S6 @ wmax = smin_p * wmax! (EXACT eigenvector identity!)
    f6_all = smin_p_all[:, None] * wmax_all

    p_best_f6 = np.zeros((N, 6), dtype=np.float64)
    for k_p in range(npb):
        gi, gj = int(gi_b[k_p]), int(gj_b[k_p])
        sp = float(smin_p_all[k_p]); sr = float(srel_min_all[k_p])
        srd = float(srad_all[k_p]); ssh = float(sshr_all[k_p]); cr = float(corr_all[k_p])
        pr_v = float(p_pr_all[k_p]); rt_v = float(p_ratio_all[k_p])
        wv = wmax_all[k_p]; fv = f6_all[k_p]
        p_svals[gi].append(sp); p_svals[gj].append(sp)
        p_rels[gi].append(sr); p_rels[gj].append(sr)
        p_rads[gi].append(srd); p_rads[gj].append(srd)
        p_shrs[gi].append(ssh); p_shrs[gj].append(ssh)
        p_corrs[gi].append(cr); p_corrs[gj].append(cr)
        if sp < p_best_val[gi]:
            p_best_val[gi] = sp; p_best_pr[gi] = pr_v; p_best_relm[gi] = rt_v; p_best_sig[gi] = sig[gj]
            pair_best_j[gi] = gj; pair_best_w[gi] = wv; p_best_f6[gi] = fv
        if sp < p_best_val[gj]:
            p_best_val[gj] = sp; p_best_pr[gj] = pr_v; p_best_relm[gj] = rt_v; p_best_sig[gj] = sig[gi]
            pair_best_j[gj] = gi; pair_best_w[gj] = np.concatenate([wv[3:], wv[:3]]); p_best_f6[gj] = np.concatenate([fv[3:], fv[:3]])

    for gi in bb_idx:
        if p_svals[gi]:
            sv = np.sort(p_svals[gi])
            pair_smin_min[gi] = sv[0]
            pair_smin_2nd[gi] = sv[1] if len(sv) >= 2 else sv[0]
            pair_smin_mean[gi] = float(np.mean(sv))
            pair_coop_ratio[gi] = sv[0] / max(s1[gi], 1e-30)
            pair_pr_best[gi] = p_best_pr[gi]
            pair_pr_rel[gi] = p_best_relm[gi]
            pair_sig_soft[gi] = p_best_sig[gi]
            pair_rel_smin[gi] = float(np.min(p_rels[gi]))
            pair_rad_smin[gi] = float(np.min(p_rads[gi]))
            pair_shear_smin[gi] = float(np.min(p_shrs[gi]))
            pair_g_corr_max[gi] = float(np.max(p_corrs[gi]))
            pair_g_corr_mean[gi] = float(np.mean(p_corrs[gi]))

    # ---- Exact 3N Relaxed Response Participation Ratio & Local Anharmonicity ----
    # For particle i, apply unit force along softest local Schur eigenvector evec_s1[i]:
    # u_i = G[:, 3*bi:3*bi+3] @ evec_s1[i]  (exact relaxed response to pushing particle i along its softest cage axis!)
    resp_pr = np.full(N, np.nan)
    resp_c1_pr = np.full(N, np.nan)
    resp_s1_ratio = np.full(N, np.nan)  # share of |u|^2 on particle i itself
    # Exact local third & fourth directional derivatives kappa2, kappa3, kappa4 along:
    # (a) relaxed single-particle soft direction u_i
    # (b) relaxed cooperative pair direction u_ij (from pair_best_j!)
    k2_u = np.full(N, np.nan); k3_u = np.full(N, np.nan); k4_u = np.full(N, np.nan)
    B3_u = np.full(N, np.nan); D4_u = np.full(N, np.nan)
    k2_p = np.full(N, np.nan); k3_p = np.full(N, np.nan); k4_p = np.full(N, np.nan)
    B3_p = np.full(N, np.nan); D4_p = np.full(N, np.nan)
    # Also finite-amplitude directional softening ratios (single-IS, zero partner min/saddle/path)
    soft_ratio_u = np.full(N, np.nan)
    soft_ratio_p = np.full(N, np.nan)
    # Purely local single-particle anharmonicity (holding ALL other particles fixed — O(z_i), ultra-cheap!)
    k2_loc = np.full(N, np.nan); k3_loc = np.full(N, np.nan); k4_loc = np.full(N, np.nan)
    B3_loc = np.full(N, np.nan)
    # Local dipole projection onto nearest neighbor void? Check max alignment of evec_s1 with open cone
    evec_void_align = np.zeros(N)

    # Precompute pair list with skin=0.6 for fast directional FD
    # Actually for pure 1-particle move, only neighbors of i change!
    # For relaxed 3N direction u_i, use extended pair list
    # Vectorized anharmonicity via exact pair potential 1D derivatives (zero FD noise!!):
    # v(r): v1=v'(r), v2=v''(r), v3=v'''(r), v4=v''''(r) -> exact analytical kappa2, kappa3, kappa4!
    x_c_pair = x
    invx2_p = 1.0 / (x_c_pair ** 2)
    invx6_p = invx2_p ** 3
    invx12_p = invx6_p * invx6_p
    v1_p = (-12.0 * invx12_p / x_c_pair + 2.0 * C2 * x_c_pair + 4.0 * C4 * x_c_pair ** 3) / sij
    v2_p = (156.0 * invx12_p * invx2_p + 2.0 * C2 + 12.0 * C4 * x_c_pair ** 2) / (sij ** 2)
    v3_p = (-2184.0 * invx12_p * invx2_p / x_c_pair + 24.0 * C4 * x_c_pair) / (sij ** 3)
    v4_p = (32760.0 * invx12_p * invx2_p * invx2_p + 24.0 * C4) / (sij ** 4)
    # Helper: exact directional k2, k3, k4 for any 3N displacement vector u (unit normalized)
    def exact_k234(u_full):
        du = u_full[i_arr] - u_full[j_arr]      # (np, 3)
        du_par = np.sum(du * nhat, axis=1)
        du2 = np.sum(du * du, axis=1)
        du_perp2 = np.maximum(du2 - du_par * du_par, 0.0)
        ir = 1.0 / rmag
        ir2 = ir * ir
        ir3 = ir2 * ir
        # Exact derivatives of v(|r + t du|) at t=0:
        # r' = du_par
        # r'' = du_perp2 / r
        # r''' = -3 du_par du_perp2 / r^2
        # r'''' = 3 du_perp2 * (4 du_par^2 - du_perp2) / r^3
        r1 = du_par
        r2 = du_perp2 * ir
        r3 = -3.0 * du_par * du_perp2 * ir2
        r4 = 3.0 * du_perp2 * (4.0 * du_par * du_par - du_perp2) * ir3
        kk2 = np.sum(v2_p * r1 * r1 + v1_p * r2)
        kk3 = np.sum(v3_p * r1**3 + 3.0 * v2_p * r1 * r2 + v1_p * r3)
        kk4 = np.sum(v4_p * r1**4 + 6.0 * v3_p * r1*r1 * r2 + v2_p * (3.0 * r2*r2 + 4.0 * r1 * r3) + v1_p * r4)
        return float(kk2), float(kk3), float(kk4)

    # Also build neighbor indices for fast local-only & FD scan
    ei_ext, ej_ext, sij_ext = extended_pairs(r, sig, L, skin=0.55)
    dr_ext0 = r[ei_ext] - r[ej_ext]
    dr_ext0 -= L * np.rint(dr_ext0 / L)
    rc2_ext = (XC * sij_ext) ** 2
    is2_ext = 1.0 / (sij_ext ** 2)

    u_full = np.zeros((N, 3), dtype=np.float64)
    # Only compute full relaxed 3N anharmonicity for backbone particles (1500 particles: ~0.6s total? Wait: check!)
    # Speed up: sparse sum over contacts using only active particles' nonzeros? No, 9000 contacts * 1500 = 13M ops ~ 0.15s in C, ~2s in Python.
    # For speed in Python, compute k2,k3,k4 with a direct vectorized batching or loop with tiny slice on contacts!
    # Actually 1500 iterations of exact_k234 on np=9000 contacts takes ~0.5s total if we only sum over particles where u!=0? No, H^+ is dense. Wait: check time!
    # Even simpler: verify exact_k234 vs FD on 1 mode when verify=True!
    for bi, gi in enumerate(bb_idx):
        # Relaxed response to softest local Schur direction
        f_dir = evec_s1[gi]
        ub = G[:, 3*bi:3*bi+3] @ f_dir        # (3*Nb,)
        unorm = np.linalg.norm(ub)
        if unorm > 0:
            ub /= unorm
            u3 = ub.reshape(Nb, 3)
            u2 = np.sum(u3 * u3, axis=1)
            s2_u = float(np.sum(u2))
            s4_u = float(np.sum(u2 * u2))
            resp_pr[gi] = (s2_u * s2_u) / max(s4_u, 1e-30)
            resp_s1_ratio[gi] = float(u2[bi] / max(s2_u, 1e-30))
            u_full[bb_idx] = u3
            kk2, kk3, kk4 = exact_k234(u_full)
            k2_u[gi], k3_u[gi], k4_u[gi] = kk2, abs(kk3), kk4
            B3_u[gi] = (2.0 * kk2**3) / max(3.0 * kk3*kk3, 1e-30)
            D4_u[gi] = (kk3*kk3 - 2.0 * kk2 * kk4) / max(kk2*kk2, 1e-30)
            # Single-IS finite-amplitude softening ratio at h_scan = 0.25 (min of +/- sign)
            du_e = u_full[ei_ext] - u_full[ej_ext]
            ev_p = 0.0; ev_m = 0.0
            for hs, sign in ((0.25, +1.0), (-0.25, -1.0)):
                dr_t = dr_ext0 + (sign * 0.25) * du_e
                r2_t = np.sum(dr_t * dr_t, axis=1)
                m_t = r2_t < rc2_ext
                x2_t = r2_t[m_t] * is2_ext[m_t]
                ix2 = 1.0 / x2_t; ix6 = ix2 ** 3
                ev = float(np.sum(ix6 * ix6 + C0 + C2 * x2_t + C4 * x2_t * x2_t)) - E_pot
                if sign > 0: ev_p = ev
                else: ev_m = ev
            soft_ratio_u[gi] = min(ev_p, ev_m) / max(0.5 * kk2 * 0.25 * 0.25, 1e-30)

        # Relaxed response to softest cooperative pair mode (using exact f6 = smin_p * wmax!)
        gj = int(pair_best_j[gi])
        if gj >= 0:
            bj = int(g2b[gj])
            f6 = p_best_f6[gi]
            up = G[:, 3*bi:3*bi+3] @ f6[:3] + G[:, 3*bj:3*bj+3] @ f6[3:]
            upn = np.linalg.norm(up)
            if upn > 0:
                up /= upn
                u_full[bb_idx] = up.reshape(Nb, 3)
                kk2, kk3, kk4 = exact_k234(u_full)
                k2_p[gi], k3_p[gi], k4_p[gi] = kk2, abs(kk3), kk4
                B3_p[gi] = (2.0 * kk2**3) / max(3.0 * kk3*kk3, 1e-30)
                D4_p[gi] = (kk3*kk3 - 2.0 * kk2 * kk4) / max(kk2*kk2, 1e-30)

        # Purely clamped single-particle anharmonicity along evec_c1[gi]
        u_full.fill(0.0)
        u_full[gi] = evec_c1[gi]
        kk2, kk3, kk4 = exact_k234(u_full)
        k2_loc[gi], k3_loc[gi], k4_loc[gi] = kk2, abs(kk3), kk4
        B3_loc[gi] = (2.0 * kk2**3) / max(3.0 * kk3*kk3, 1e-30)

        # Alignment of softest Schur axis with largest open pocket cone
        if len(nbrs[gi]) > 0:
            U = np.array(nbr_u[gi])
            cone_vals = np.max(FIB120 @ U.T, axis=1)
            q_open = FIB120[np.argmin(cone_vals)]
            evec_void_align[gi] = abs(float(np.dot(q_open, evec_s1[gi])))

    if verify:
        # Verify exact_k234 vs central FD on backbone particle 0!
        bi = 0; gi = int(bb_idx[0])
        ub = G[:, 3*bi:3*bi+3] @ evec_s1[gi]; ub /= np.linalg.norm(ub)
        u_f = np.zeros((N, 3)); u_f[bb_idx] = ub.reshape(Nb, 3)
        ek2, ek3, ek4 = exact_k234(u_f)
        h = 1e-3
        def Ev(t):
            rt = r + t * u_f
            return energy_only(rt, ei_ext, ej_ext, sij_ext, L)
        ep2, ep1, e0, em1, em2 = Ev(2*h), Ev(h), Ev(0.0), Ev(-h), Ev(-2*h)
        fk2 = (-ep2 + 16*ep1 - 30*e0 + 16*em1 - em2) / (12 * h**2)
        fk3 = (ep2 - 2*ep1 + 2*em1 - em2) / (2 * h**3)
        fk4 = (ep2 - 4*ep1 + 6*e0 - 4*em1 + em2) / (h**4)
        print(f"Verify k234 (p={gi}): exact=({ek2:.6f},{ek3:.6f},{ek4:.6f}) fd=({fk2:.6f},{fk3:.6f},{fk4:.6f})")

    # Local number density within 1.8 * 1.0 (purely positional)
    local_rho = np.zeros(N, dtype=np.float64)
    bs = 300
    for i0 in range(0, N, bs):
        i1 = min(N, i0 + bs)
        d = r[i0:i1, None, :] - r[None, :, :]
        d -= L * np.rint(d / L)
        r2 = np.sum(d * d, axis=2)
        local_rho[i0:i1] = np.sum(r2 < 1.8 * 1.8, axis=1) - 1

    # Steinhardt q4, q6
    q4, q6 = steinhardt_q4_q6_per_particle(N, i_arr, j_arr, dr, rmag)

    # Ratios & derived features
    s_trace = s1 + s2 + s3
    c_trace = c1 + c2 + c3
    s_aniso = s1 / np.maximum(s3, 1e-30)
    c_aniso = c1 / np.maximum(c3, 1e-30)
    relax_ratio = s1 / np.maximum(c1, 1e-30)
    dw_all = scatter_bb(dw_bb)
    invw_all = scatter_bb(invw_bb)
    loc_ipr_all = scatter_bb(loc_ipr_bb)
    # Local effective frequency omega_eff = sqrt(1 / dw_i) (or s1 / dw)
    s1_dw_prod = s1 * dw_all
    # Soft-spot local cluster: average & max of s1_rel? Use log(s1/s1_med)
    # Cooperative small-particle score ratios
    sig_pair_max = np.maximum(sig, nbr_sig_min)
    sig_contrast = sig / np.maximum(nbr_sig_min, 1e-30)

    out = dict(
        N=N, L=L, E_pot=E_pot, Nb=Nb, n_zero=n_zero, lam_med=lam_med,
        qlm_cw_count=qlm_cw_count, qlm_krz_count=qlm_krz_count,
        s1_med=s1_med, c1_med=c1_med,
        active=active, sig=sig, r=r,
        # Baselines
        qlm_sum_cw=qlm_sum_cw, qlm_max_cw=qlm_max_cw,
        qlm_sum_krz=qlm_sum_krz, qlm_max_krz=qlm_max_krz,
        qlm_invw2_low=qlm_invw2_low, qlm_sum_all_loc=qlm_sum_all_loc,
        qlm_invw2_all_loc=qlm_invw2_all_loc,
        qlm_soft_005=qlm_soft_005, qlm_soft_02=qlm_soft_02,
        dw_all=dw_all, invw_all=invw_all, loc_ipr_all=loc_ipr_all,
        # Single-particle harmonic Schur & clamped stiffness
        s1=s1, s2=s2, s3=s3, s_trace=s_trace, s_aniso=s_aniso,
        c1=c1, c2=c2, c3=c3, c_trace=c_trace, c_aniso=c_aniso,
        relax_ratio=relax_ratio, s1_dw_prod=s1_dw_prod,
        # Pair Schur & cooperative cage features
        pair_smin_min=pair_smin_min, pair_smin_2nd=pair_smin_2nd, pair_smin_mean=pair_smin_mean,
        pair_coop_ratio=pair_coop_ratio, pair_pr_best=pair_pr_best, pair_pr_rel=pair_pr_rel,
        pair_shear_smin=pair_shear_smin, pair_rad_smin=pair_rad_smin,
        pair_rel_smin=pair_rel_smin, pair_rel_rad=pair_rad_smin, pair_rel_shr=pair_shear_smin,
        pair_g_corr_max=pair_g_corr_max, pair_g_corr_mean=pair_g_corr_mean,
        pair_sig_soft=pair_sig_soft, pair_best_j=pair_best_j,
        # Relaxed response & anharmonicity
        resp_pr=resp_pr, resp_s1_ratio=resp_s1_ratio,
        k2_u=k2_u, k3_u=k3_u, k4_u=k4_u, B3_u=B3_u, D4_u=D4_u, soft_ratio_u=soft_ratio_u,
        k2_p=k2_p, k3_p=k3_p, k4_p=k4_p, B3_p=B3_p, D4_p=D4_p,
        k2_loc=k2_loc, k3_loc=k3_loc, k4_loc=k4_loc, B3_loc=B3_loc,
        # Local geometry & packing
        z_all=z_all.astype(np.float64), z_hard=z_hard.astype(np.float64),
        ps_med=ps_med, ps_max=ps_max, ps_min=ps_min,
        f_mean=f_mean, f_max=f_max, k_min_c=k_min_c, k_mean_c=k_mean_c,
        x_mean_c=x_mean_c, x_max_c=x_max_c,
        void_cos_min=void_cos_min, evec_void_align=evec_void_align,
        nbr_s1_min=nbr_s1_min, nbr_s1_2nd=nbr_s1_2nd, nbr_s1_mean=nbr_s1_mean,
        nbr_s1_geom=nbr_s1_geom, nbr_c1_min=nbr_c1_min,
        nbr_sig_min=nbr_sig_min, nbr_sig_2nd=nbr_sig_2nd, nbr_sig_mean=nbr_sig_mean,
        sig_pair_max=sig_pair_max, sig_contrast=sig_contrast,
        local_rho=local_rho, q4=q4, q6=q6,
        # Also save lowest 20 mode eigenvectors? No, keep files tiny! Save evals_low (100) for diagnostics
        evals_low=evals[:100], pr_raw_low=pr_raw[:100],
        elapsed_s=time.time() - t0,
    )
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("indir")
    ap.add_argument("outdir")
    ap.add_argument("--verify", action="store_true")
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--nshards", type=int, default=1)
    ap.add_argument("--pattern", default="is_*.bin")
    ap.add_argument("--only_list", default="")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)
    if args.only_list:
        names = [line.strip() for line in open(args.only_list) if line.strip()]
        files = [os.path.join(args.indir, nm) for nm in names if os.path.exists(os.path.join(args.indir, nm))]
    else:
        files = sorted(glob.glob(os.path.join(args.indir, args.pattern)))
    files = files[args.shard::args.nshards]
    print(f"Shard {args.shard}/{args.nshards}: {len(files)} IS files")
    for idx, fpath in enumerate(files):
        base = os.path.basename(fpath).replace(".bin", ".npz")
        out_path = os.path.join(args.outdir, base)
        if os.path.exists(out_path) and not args.verify:
            continue
        feats = compute_is_features(fpath, verify=(args.verify and idx == 0))
        np.savez_compressed(out_path, **feats)
        if (idx + 1) % 5 == 0 or idx == 0 or (idx + 1) == len(files):
            print(f"[{idx+1}/{len(files)}] {base} Nb={feats['Nb']} qlm_cw={feats['qlm_cw_count']} qlm_krz={feats['qlm_krz_count']} s1_med={feats['s1_med']:.2f} ({feats['elapsed_s']:.2f}s)", flush=True)


if __name__ == "__main__":
    main()
