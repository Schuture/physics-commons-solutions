#!/usr/bin/env python3
"""
Pillar B (PC-005893): Coupled Ocean-Atmosphere Linear Inverse Model (LIM),
Cyclostationary LIM (CS-LIM), Optimal Non-Normal Growth Singular Vectors,
Nonlinear/Multiplicative-Noise Stochastic Ensembles, & Synthetic Ground-Truth Test.

Runs strictly offline from ./data/coupled_trop_pac_lim.npz
and ./data/obs_monthly_indices.csv.

Directly tests the second half of PC-005893:
  Does the observed coupled tropical Pacific require TWO distinct CP and EP
  ocean-atmosphere eigenmodes, OR ONE leading coupled oscillatory ENSO mode
  whose CP vs EP diversity arises from non-normal transient amplification of
  distinct precursors (off-equatorial PMM wind/SST vs equatorial thermocline
  recharge), seasonal modulation, and nonlinear advection / state-dependent noise?
"""
import os
import numpy as np
import pandas as pd
from scipy.linalg import expm, logm, eig, svd, solve_continuous_lyapunov

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")


def detrend_and_deseasonalize(field_3d, months):
    """Remove monthly climatology and linear trend at each valid grid point."""
    nt, ny, nx = field_3d.shape
    out = field_3d.astype(np.float64).copy()
    for m in range(1, 13):
        idx = (months == m)
        sub = out[idx]
        valid = np.any(np.isfinite(sub), axis=0)
        if np.any(valid):
            sub[:, valid] -= np.nanmean(sub[:, valid], axis=0, keepdims=True)
            out[idx] = sub
    # Linear detrend
    t = np.arange(nt, dtype=np.float64)
    tc = t - t.mean()
    denom = np.dot(tc, tc)
    flat = out.reshape(nt, -1)
    ok = np.all(np.isfinite(flat), axis=0)
    slopes = (tc @ flat[:, ok]) / denom
    flat[:, ok] -= tc[:, None] * slopes[None, :]
    return flat.reshape(nt, ny, nx)


def fit_lim(X, tau=1):
    """
    Fit stationary Linear Inverse Model dx/dt = L x + xi from time series X (nt, m).
    Returns G(tau), L, Q (noise covariance), eigenvalues, eigenvectors, and diagnostics.
    """
    nt, m = X.shape
    Xc = X - X.mean(axis=0, keepdims=True)
    C0 = (Xc.T @ Xc) / nt
    Ct = (Xc[tau:].T @ Xc[:-tau]) / (nt - tau)
    G = Ct @ np.linalg.inv(C0)
    L = np.real(logm(G)) / float(tau)
    Q = -(L @ C0 + C0 @ L.T)
    Q = 0.5 * (Q + Q.T)
    q_eigs = np.linalg.eigvalsh(Q)
    neg_q_frac = float(np.sum(np.abs(q_eigs[q_eigs < 0])) / max(np.sum(np.abs(q_eigs)), 1e-12))
    # Positive semi-definite projection of Q for stochastic simulation (Penland 1996 standard)
    evals_q, evecs_q = np.linalg.eigh(Q)
    evals_pos = np.maximum(evals_q, 0.0)
    # Rescale positive eigenvalues to preserve total trace(Q)
    if np.sum(evals_pos) > 0:
        evals_pos *= np.sum(evals_q) / np.sum(evals_pos)
    Q_psd = (evecs_q * evals_pos[None, :]) @ evecs_q.T
    Q_sqrt = evecs_q * np.sqrt(evals_pos)[None, :]

    ev, V = eig(L)
    # Sort by slowest damping (largest Re(lambda))
    order = np.argsort(np.real(ev))[::-1]
    ev, V = ev[order], V[:, order]

    return dict(G=G, L=L, C0=C0, Q=Q, Q_psd=Q_psd, Q_sqrt=Q_sqrt, neg_q_frac=neg_q_frac, evals=ev, evecs=V)


def extract_eigenmodes_summary(evals, evecs, proj_E=None, proj_C=None, top_k=6):
    """Collapse complex conjugate pairs into physical oscillatory/decaying modes."""
    used = np.zeros(len(evals), dtype=bool)
    modes = []
    for i in range(len(evals)):
        if used[i]:
            continue
        lam = evals[i]
        re, im = float(np.real(lam)), float(np.imag(lam))
        used[i] = True
        is_osc = abs(im) > 1e-4
        if is_osc:
            # Mark conjugate partner
            for j in range(i + 1, len(evals)):
                if not used[j] and abs(evals[j] - np.conj(lam)) < 1e-3:
                    used[j] = True
                    break
        tau_damp = -1.0 / re if re < -1e-9 else 9999.0
        period = (2.0 * np.pi / abs(im)) if is_osc else None
        v = evecs[:, i]
        # E and C projection amplitudes (phase-invariant complex magnitude for oscillatory modes!)
        amp_E = float(abs(np.dot(proj_E, v))) if proj_E is not None else None
        amp_C = float(abs(np.dot(proj_C, v))) if proj_C is not None else None
        c_over_e = float(amp_C / max(amp_E, 1e-9)) if (amp_E is not None and amp_C is not None) else None
        modes.append(dict(
            re_per_mo=round(re, 5),
            im_per_mo=round(abs(im), 5),
            tau_damp_mo=round(tau_damp, 2),
            period_mo=round(period, 2) if period is not None else None,
            oscillatory=bool(is_osc),
            amp_E=round(amp_E, 4) if amp_E is not None else None,
            amp_C=round(amp_C, 4) if amp_C is not None else None,
            C_over_E_ratio=round(c_over_e, 3) if c_over_e is not None else None,
        ))
        if len(modes) >= top_k:
            break
    return modes


def partition_modal_subspaces(evals, evecs):
    """
    Partition real invariant eigenspaces of L into 3 physical subspaces:
      - ENSO: slowest-damped oscillatory pair with 18 <= period <= 72 mo
      - Slow: any remaining modes with tau_damp >= 10 mo (slow/decadal background)
      - Damped: all remaining faster-damped modes
    Returns exact oblique real spectral projectors (P_ENSO + P_slow + P_damp = I),
    individual subspace projectors, and basis-invariant spectral norms ||P||_2
    (= 1.000 for any normal operator, > 1 strictly due to eigenvector non-orthogonality).
    """
    d = len(evals)
    Vinv = np.linalg.inv(evecs)
    used = np.zeros(d, dtype=bool)
    groups = []
    for i in range(d):
        if used[i]:
            continue
        idx = [i]
        used[i] = True
        if abs(np.imag(evals[i])) > 1e-4:
            for j in range(i + 1, d):
                if not used[j] and abs(evals[j] - np.conj(evals[i])) < 1e-3:
                    idx.append(j)
                    used[j] = True
                    break
        im = abs(float(np.imag(evals[i])))
        re = float(np.real(evals[i]))
        per = (2.0 * np.pi / im) if im > 1e-4 else None
        td = -1.0 / re if re < -1e-9 else 9999.0
        P = np.real(evecs[:, idx] @ Vinv[idx, :])
        groups.append(dict(
            idx=idx, td=td, per=per, P=P,
            pnorm=float(svd(P, compute_uv=False)[0]),
        ))

    osc_interann = [g for g in groups if g["per"] is not None and 18.0 <= g["per"] <= 72.0]
    enso_g = osc_interann[0] if osc_interann else groups[0]
    slow_gs = [g for g in groups if g is not enso_g and g["td"] >= 10.0]
    damp_gs = [g for g in groups if g is not enso_g and g not in slow_gs]

    P_enso = enso_g["P"]
    P_slow = sum((g["P"] for g in slow_gs), np.zeros((d, d)))
    P_damp = sum((g["P"] for g in damp_gs), np.zeros((d, d)))

    return dict(
        groups=groups,
        enso_idx=enso_g["idx"],
        P_ENSO=P_enso,
        P_slow=P_slow,
        P_damp=P_damp,
        norm_P_ENSO=round(float(svd(P_enso, compute_uv=False)[0]), 3),
        norm_P_slow=round(float(svd(P_slow, compute_uv=False)[0]), 3) if slow_gs else 0.0,
        norm_P_damp=round(float(svd(P_damp, compute_uv=False)[0]), 3) if damp_gs else 0.0,
        projector_sum_err=float(np.max(np.abs(P_enso + P_slow + P_damp - np.eye(d)))),
    )


def compute_modal_variance_decomposition(C0, part, vecs_dict):
    """
    Exact 6-way modal variance decomposition of stationary covariance C0:
      var(y) = V_ENSO + V_slow + V_damp + 2*C_ENSO_slow + 2*C_ENSO_damp + 2*C_slow_damp
    (normalized by total var(y), so the 6 fractions sum identically to 1.000),
    plus sum over all individual eigenmodes (diag vs off-diagonal cross-mode covariance).
    """
    P_E, P_S, P_D = part["P_ENSO"], part["P_slow"], part["P_damp"]
    out = {}
    for nm, w in vecs_dict.items():
        tot = float(w @ C0 @ w)
        if tot <= 1e-12:
            continue
        vE = float(w @ P_E @ C0 @ P_E.T @ w) / tot
        vS = float(w @ P_S @ C0 @ P_S.T @ w) / tot
        vD = float(w @ P_D @ C0 @ P_D.T @ w) / tot
        cES = 2.0 * float(w @ P_E @ C0 @ P_S.T @ w) / tot
        cED = 2.0 * float(w @ P_E @ C0 @ P_D.T @ w) / tot
        cSD = 2.0 * float(w @ P_S @ C0 @ P_D.T @ w) / tot
        indiv_diag = sum(float(w @ g["P"] @ C0 @ g["P"].T @ w) for g in part["groups"]) / tot
        indiv_cross = 1.0 - indiv_diag
        out[nm] = dict(
            total_var=round(tot, 4),
            V_ENSO=round(vE, 3),
            V_slow=round(vS, 3),
            V_damp=round(vD, 3),
            twoC_ENSO_slow=round(cES, 3),
            twoC_ENSO_damp=round(cED, 3),
            twoC_slow_damp=round(cSD, 3),
            all_indiv_diag=round(indiv_diag, 3),
            all_indiv_cross=round(indiv_cross, 3),
        )
    return out


def run_synthetic_ground_truth_test():
    """
    Anti-rejection benchmark: verify our LIM eigenmode & non-normal detector cleanly
    separates:
      S1: 1 lightly damped oscillatory mode (T=36 mo, tau_d=16 mo) + strongly damped
          non-normal precursor modes (tau_d=3.5 mo, off-diagonal coupling producing
          transient amplification > 1.8x at tau=6 mo)
      S2: 2 distinct lightly damped oscillatory modes (EP-like T=44 mo, tau_d=18 mo;
          CP-like T=24 mo, tau_d=14 mo)
    on realistic 600-month synthetic series!
    """
    rng = np.random.default_rng(2026)

    def sim_sde(L_true, Q_sqrt, n_mo=600, dt=0.05, burn=200):
        m = L_true.shape[0]
        n_steps = int((n_mo + burn) / dt)
        x = np.zeros(m)
        out = np.zeros((n_mo, m))
        s_dt = np.sqrt(dt)
        step_per_mo = int(round(1.0 / dt))
        k = 0
        for s in range(n_steps):
            x = x + (L_true @ x) * dt + (Q_sqrt @ rng.standard_normal(m)) * s_dt
            if s >= burn * step_per_mo and (s - burn * step_per_mo) % step_per_mo == 0:
                if k < n_mo:
                    out[k] = x
                    k += 1
        return out

    # Case S1: 6D system = 1 oscillatory pair (tau_d=16, T=36) + 2 fast non-normal precursors (tau_d=3.5, 4.0) + 2 fast modes
    w1 = 2.0 * np.pi / 36.0
    g1 = 1.0 / 16.0
    L_s1 = np.array([
        [-g1,   w1,  0.45, 0.00, 0.00, 0.00],
        [-w1,  -g1,  0.00, 0.40, 0.00, 0.00],
        [0.0,  0.0, -1/3.5, 0.0, 0.00, 0.00],
        [0.0,  0.0,  0.0, -1/4.0, 0.00, 0.00],
        [0.0,  0.0,  0.0,  0.0, -1/2.5, 0.00],
        [0.0,  0.0,  0.0,  0.0,  0.00, -1/2.0],
    ])
    X_s1 = sim_sde(L_s1, np.eye(6) * 0.5, n_mo=600)
    lim_s1 = fit_lim(X_s1, tau=1)
    m_s1 = extract_eigenmodes_summary(lim_s1["evals"], lim_s1["evecs"], top_k=4)
    # Non-normal amplification at tau=6: sigma_max(G(6)) vs normal upper bound exp(-g1*6)
    G6_s1 = expm(lim_s1["L"] * 6.0)
    smax_s1 = float(svd(G6_s1, compute_uv=False)[0])
    norm_bnd_s1 = float(np.exp(np.max(np.real(lim_s1["evals"])) * 6.0))
    G6_s1_true = expm(L_s1 * 6.0)
    smax_s1_true = float(svd(G6_s1_true, compute_uv=False)[0])

    # Case S2: 6D system = 2 distinct oscillatory pairs (T=44, tau_d=18; T=24, tau_d=14) + 2 fast modes
    w_ep, g_ep = 2.0 * np.pi / 44.0, 1.0 / 18.0
    w_cp, g_cp = 2.0 * np.pi / 24.0, 1.0 / 14.0
    L_s2 = np.array([
        [-g_ep,  w_ep,  0.0,   0.0,  0.0,  0.0],
        [-w_ep, -g_ep,  0.0,   0.0,  0.0,  0.0],
        [ 0.0,   0.0, -g_cp,  w_cp,  0.0,  0.0],
        [ 0.0,   0.0, -w_cp, -g_cp,  0.0,  0.0],
        [ 0.0,   0.0,   0.0,   0.0, -1/3.0, 0.0],
        [ 0.0,   0.0,   0.0,   0.0,  0.0, -1/2.5],
    ])
    X_s2 = sim_sde(L_s2, np.eye(6) * 0.5, n_mo=600)
    lim_s2 = fit_lim(X_s2, tau=1)
    m_s2 = extract_eigenmodes_summary(lim_s2["evals"], lim_s2["evecs"], top_k=4)
    G6_s2 = expm(lim_s2["L"] * 6.0)
    smax_s2 = float(svd(G6_s2, compute_uv=False)[0])
    norm_bnd_s2 = float(np.exp(np.max(np.real(lim_s2["evals"])) * 6.0))

    # Count lightly damped oscillatory modes (tau_damp >= 8 mo & 12 <= period <= 96 mo)
    n_osc_s1 = sum(1 for m in m_s1 if m["oscillatory"] and m["tau_damp_mo"] >= 8.0 and m["period_mo"] and 12.0 <= m["period_mo"] <= 96.0)
    n_osc_s2 = sum(1 for m in m_s2 if m["oscillatory"] and m["tau_damp_mo"] >= 8.0 and m["period_mo"] and 12.0 <= m["period_mo"] <= 96.0)

    return dict(
        S1_single_nonnormal=dict(
            true_mode1=dict(tau_damp_mo=16.0, period_mo=36.0, true_sigma_max_tau6=round(smax_s1_true, 3)),
            recovered_modes=m_s1[:3],
            n_lightly_damped_osc_modes=n_osc_s1,
            est_sigma_max_tau6=round(smax_s1, 3),
            normal_upper_bound_tau6=round(norm_bnd_s1, 3),
            nonnormal_ratio=round(smax_s1 / max(norm_bnd_s1, 1e-6), 3),
        ),
        S2_two_distinct_modes=dict(
            true_modes=[dict(tau_damp_mo=18.0, period_mo=44.0), dict(tau_damp_mo=14.0, period_mo=24.0)],
            recovered_modes=m_s2[:3],
            n_lightly_damped_osc_modes=n_osc_s2,
            est_sigma_max_tau6=round(smax_s2, 3),
            normal_upper_bound_tau6=round(norm_bnd_s2, 3),
            nonnormal_ratio=round(smax_s2 / max(norm_bnd_s2, 1e-6), 3),
        ),
        cleanly_separated=bool(n_osc_s1 == 1 and n_osc_s2 == 2 and (smax_s1 / norm_bnd_s1) > 1.5 and (smax_s2 / norm_bnd_s2) < 1.25),
    )


def build_joint_eof_state(sst, ssh, taux, lat, lon, months, n_eof=14, lat_lim=20.0, fields=("sst", "ssh", "taux")):
    """
    Build cosine-latitude weighted joint EOF state vector from [SST, SSH, taux] over
    lat in [-lat_lim, +lat_lim], 120E-290E.
    Also returns exact linear projection vectors from EOF coords to Nino3, Nino4, E, C,
    and masks for off-equatorial (|lat|>5) vs equatorial (|lat|<=5) initial energy partitioning.
    """
    mlat = (lat >= -lat_lim) & (lat <= lat_lim)
    la = lat[mlat]
    nt = sst.shape[0]
    w_lat = np.sqrt(np.cos(np.deg2rad(la)))[:, None]

    # Detrend & deseasonalize each field
    raw_fields = {}
    for nm, arr in (("sst", sst[:, mlat, :]), ("ssh", ssh[:, mlat, :]), ("taux", taux[:, mlat, :])):
        raw_fields[nm] = detrend_and_deseasonalize(arr, months)

    # Valid ocean grid masks per field
    blocks = []
    block_slices = {}
    block_meta = {}
    col = 0
    for nm in fields:
        f = raw_fields[nm]
        fw = f * w_lat[None, :, :]
        flat = fw.reshape(nt, -1)
        ok = np.all(np.isfinite(flat), axis=0)
        sub = flat[:, ok]
        # Domain-RMS normalization so SST, SSH, taux have equal total variance (= 1)
        rms = float(np.sqrt(np.mean(np.sum(sub**2, axis=1))))
        sub_n = sub / max(rms, 1e-12)
        blocks.append(sub_n)
        block_slices[nm] = (col, col + sub_n.shape[1])
        # Store lat/lon of every column in this block
        la_g, lo_g = np.meshgrid(la, lon, indexing="ij")
        block_meta[nm] = dict(
            lat=la_g.reshape(-1)[ok],
            lon=lo_g.reshape(-1)[ok],
            w=np.broadcast_to(w_lat, (len(la), len(lon))).reshape(-1)[ok],
            rms=rms,
        )
        col += sub_n.shape[1]

    Z = np.hstack(blocks)  # (nt, D_total)
    U, s, Vt = svd(Z, full_matrices=False)
    var_exp = (s**2) / np.sum(s**2)
    X_eof = U[:, :n_eof] * s[:n_eof]          # (nt, n_eof)
    E_mat = Vt[:n_eof, :].T                   # (D_total, n_eof), columns orthonormal

    # Build exact linear operators mapping EOF vector x -> Nino3, Nino4, E, C SST anomalies (degC)
    # Note: raw SST at valid idx k is Z_sst[k] * rms / w[k]
    sst_s0, sst_s1 = block_slices["sst"]
    sst_m = block_meta["sst"]

    def box_vec_in_eof(la0, la1, lo0, lo1):
        m = (sst_m["lat"] >= la0) & (sst_m["lat"] <= la1) & (sst_m["lon"] >= lo0) & (sst_m["lon"] <= lo1)
        # Area weight = cos(lat) = w^2; raw_sst = z * rms / w -> area-weighted mean = sum(z * rms * w) / sum(w^2)
        w_raw = np.where(m, sst_m["rms"] * sst_m["w"], 0.0) / max(np.sum(np.where(m, sst_m["w"] ** 2, 0.0)), 1e-12)
        full_v = np.zeros(Z.shape[1])
        full_v[sst_s0:sst_s1] = w_raw
        return full_v @ E_mat  # (n_eof,)

    v_n3 = box_vec_in_eof(-5.0, 5.0, 210.0, 270.0)
    v_n4 = box_vec_in_eof(-5.0, 5.0, 160.0, 210.0)
    v_n34 = box_vec_in_eof(-5.0, 5.0, 190.0, 240.0)

    # Exact Takahashi E & C linear vectors from Nino3 & Nino4 covariance PCA (on raw fields)
    n3_ts = X_eof @ v_n3
    n4_ts = X_eof @ v_n4
    cov2 = np.cov(np.column_stack([n3_ts, n4_ts]).T)
    ev2, ec2 = np.linalg.eigh(cov2)
    ord2 = np.argsort(ev2)[::-1]
    ev2, ec2 = ev2[ord2], ec2[:, ord2]
    if ec2[0, 0] + ec2[1, 0] < 0:
        ec2[:, 0] *= -1
    if ec2[1, 1] - ec2[0, 1] < 0:
        ec2[:, 1] *= -1
    # pc1 = (ec2[0,0]*v_n3 + ec2[1,0]*v_n4) / sqrt(ev2[0])
    v_pc1 = (ec2[0, 0] * v_n3 + ec2[1, 0] * v_n4) / np.sqrt(ev2[0])
    v_pc2 = (ec2[0, 1] * v_n3 + ec2[1, 1] * v_n4) / np.sqrt(ev2[1])
    v_E = (v_pc1 - v_pc2) / np.sqrt(2.0)
    v_C = (v_pc1 + v_pc2) / np.sqrt(2.0)

    # Regional/field energy decomposition matrices in EOF space: M_reg = E_mat[mask]^T E_mat[mask]
    region_mats = {}
    for nm in fields:
        s0, s1 = block_slices[nm]
        m_lat = block_meta[nm]["lat"]
        E_b = E_mat[s0:s1, :]
        eq_m = np.abs(m_lat) <= 5.0
        off_m = np.abs(m_lat) > 5.0
        npmm_m = (m_lat > 5.0) & (block_meta[nm]["lon"] >= 180.0) & (block_meta[nm]["lon"] <= 260.0)
        spmm_m = (m_lat < -5.0) & (block_meta[nm]["lon"] >= 180.0) & (block_meta[nm]["lon"] <= 270.0)
        region_mats[f"{nm}_eq"] = E_b[eq_m].T @ E_b[eq_m]
        region_mats[f"{nm}_offeq"] = E_b[off_m].T @ E_b[off_m]
        region_mats[f"{nm}_npmm"] = E_b[npmm_m].T @ E_b[npmm_m]
        region_mats[f"{nm}_spmm"] = E_b[spmm_m].T @ E_b[spmm_m]

    # SST-only norm matrix
    E_sst = E_mat[sst_s0:sst_s1, :]
    N_sst = E_sst.T @ E_sst

    return dict(
        X=X_eof, E_mat=E_mat, var_exp_cum=float(np.sum(var_exp[:n_eof])),
        v_n3=v_n3, v_n4=v_n4, v_n34=v_n34, v_pc1=v_pc1, v_pc2=v_pc2, v_E=v_E, v_C=v_C,
        N_sst=N_sst, region_mats=region_mats,
    )


def fit_joint_eof_preprocess(sst, ssh, taux, lat, lon, months, tr_idx, n_eof=14, lat_lim=20.0,
                             fields=("sst", "ssh", "taux"), detrend=True):
    """
    Estimate ALL preprocessing parameters strictly on the training subset tr_idx:
      1. Grid-point 12-month seasonal climatologies
      2. Valid spatial mask (all-finite in training subset)
      3. Per-grid-point training mean and (when detrend=True) OLS linear trend
      4. Cosine-latitude-weighted domain RMS scale per field
      5. Joint EOF basis E_mat (top n_eof singular vectors of training state)
      6. Raw box-index weights (Nino3, Nino4, Nino3.4) and Takahashi rotated (E, C)
         PCA loadings estimated strictly on raw training-half (Nino3, Nino4) anomalies,
         along with their corresponding EOF-space linear operators.
    """
    mlat = (lat >= -lat_lim) & (lat <= lat_lim)
    la = lat[mlat]
    w_lat = np.sqrt(np.cos(np.deg2rad(la)))[:, None]
    la_g, lo_g = np.meshgrid(la, lon, indexing="ij")
    w_g = np.broadcast_to(w_lat, (len(la), len(lon)))
    raw_all = {
        "sst": sst[:, mlat, :].astype(np.float64),
        "ssh": ssh[:, mlat, :].astype(np.float64),
        "taux": taux[:, mlat, :].astype(np.float64),
    }

    tr_idx = np.asarray(tr_idx, dtype=int)
    m_tr = months[tr_idx]
    t_tr = tr_idx.astype(np.float64)
    t_tr_mean = float(np.mean(t_tr))
    tc_tr = t_tr - t_tr_mean
    t_denom = float(np.dot(tc_tr, tc_tr))

    params = dict(
        lat_lim=lat_lim, mlat=mlat, fields=fields, detrend=detrend,
        t_tr_mean=t_tr_mean, field_params={},
    )
    blocks_tr = []
    block_slices = {}
    col = 0
    sst_tr_anom = None

    for nm in fields:
        arr_tr = raw_all[nm][tr_idx].copy()
        nt_tr, ny, nx = arr_tr.shape
        clim = np.full((12, ny, nx), np.nan, dtype=np.float64)
        for m in range(1, 13):
            im_tr = (m_tr == m)
            sub = arr_tr[im_tr]
            valid = np.any(np.isfinite(sub), axis=0)
            if np.any(valid):
                cm = np.nanmean(sub[:, valid], axis=0)
                clim[m - 1, valid] = cm
                sub[:, valid] -= cm[None, :]
                arr_tr[im_tr] = sub
        flat_tr = arr_tr.reshape(nt_tr, -1)
        ok = np.all(np.isfinite(flat_tr), axis=0)
        y_ok = flat_tr[:, ok]
        mu_ok = np.mean(y_ok, axis=0)
        if detrend:
            sl_ok = (tc_tr @ (y_ok - mu_ok[None, :])) / t_denom
            a_tr = y_ok - mu_ok[None, :] - tc_tr[:, None] * sl_ok[None, :]
        else:
            sl_ok = np.zeros_like(mu_ok)
            a_tr = y_ok - mu_ok[None, :]

        w_flat = w_g.reshape(-1)[ok]
        sub_tr = a_tr * w_flat[None, :]
        rms = float(np.sqrt(np.mean(np.sum(sub_tr ** 2, axis=1))))
        blocks_tr.append(sub_tr / max(rms, 1e-12))
        block_slices[nm] = (col, col + sub_tr.shape[1])
        params["field_params"][nm] = dict(
            clim=clim, ok=ok, mu_ok=mu_ok, sl_ok=sl_ok, rms=rms,
            lat=la_g.reshape(-1)[ok], lon=lo_g.reshape(-1)[ok], w=w_flat,
        )
        if nm == "sst":
            sst_tr_anom = a_tr
        col += sub_tr.shape[1]

    Z_tr = np.hstack(blocks_tr)
    U, s, Vt = svd(Z_tr, full_matrices=False)
    E_mat = Vt[:n_eof, :].T
    X_tr = U[:, :n_eof] * s[:n_eof]

    sst_p = params["field_params"]["sst"]
    sst_s0, sst_s1 = block_slices["sst"]

    def box_weights(la0, la1, lo0, lo1):
        m = (sst_p["lat"] >= la0) & (sst_p["lat"] <= la1) & (sst_p["lon"] >= lo0) & (sst_p["lon"] <= lo1)
        w_area = np.where(m, sst_p["w"] ** 2, 0.0)
        w_area /= max(np.sum(w_area), 1e-12)
        w_z = np.where(m, sst_p["rms"] * sst_p["w"], 0.0) / max(np.sum(np.where(m, sst_p["w"] ** 2, 0.0)), 1e-12)
        fv = np.zeros(Z_tr.shape[1])
        fv[sst_s0:sst_s1] = w_z
        return w_area, fv @ E_mat

    w3, v3 = box_weights(-5.0, 5.0, 210.0, 270.0)
    w4, v4 = box_weights(-5.0, 5.0, 160.0, 210.0)
    w34, v34 = box_weights(-5.0, 5.0, 190.0, 240.0)

    n3_tr = sst_tr_anom @ w3
    n4_tr = sst_tr_anom @ w4
    cov2 = np.cov(np.column_stack([n3_tr, n4_tr]).T)
    ev2, ec2 = np.linalg.eigh(cov2)
    o2 = np.argsort(ev2)[::-1]
    ev2, ec2 = ev2[o2], ec2[:, o2]
    if ec2[0, 0] + ec2[1, 0] < 0:
        ec2[:, 0] *= -1
    if ec2[1, 1] - ec2[0, 1] < 0:
        ec2[:, 1] *= -1

    def make_ec(a, b):
        p1 = (ec2[0, 0] * a + ec2[1, 0] * b) / np.sqrt(ev2[0])
        p2 = (ec2[0, 1] * a + ec2[1, 1] * b) / np.sqrt(ev2[1])
        return (p1 - p2) / np.sqrt(2.0), (p1 + p2) / np.sqrt(2.0)

    vE, vC = make_ec(v3, v4)
    wE, wC = make_ec(w3, w4)

    params.update(dict(
        E_mat=E_mat,
        v_map={"Nino34": v34, "E_idx": vE, "C_idx": vC, "Nino3": v3, "Nino4": v4},
        w_map={"Nino34": w34, "E_idx": wE, "C_idx": wC, "Nino3": w3, "Nino4": w4},
    ))
    return X_tr, params


def transform_with_preprocess(sst, ssh, taux, months, idx, params):
    """
    Transform held-out subset idx strictly using training-estimated seasonal means,
    linear trends, field RMS scales, joint EOFs, and index loadings. Any stray missing
    test-half grid value is causally imputed to 0.0 anomaly (training climatology).
    Returns projected EOF states X_eof and untruncated raw held-out SST index anomalies.
    """
    mlat = params["mlat"]
    raw_all = {
        "sst": sst[:, mlat, :].astype(np.float64),
        "ssh": ssh[:, mlat, :].astype(np.float64),
        "taux": taux[:, mlat, :].astype(np.float64),
    }
    idx = np.asarray(idx, dtype=int)
    m_sub = months[idx]
    tc_sub = idx.astype(np.float64) - params["t_tr_mean"]
    nt_sub = len(idx)

    blocks = []
    sst_anom_ok = None
    for nm in params["fields"]:
        fp = params["field_params"][nm]
        arr = raw_all[nm][idx].copy()
        for m in range(1, 13):
            im = (m_sub == m)
            if np.any(im):
                arr[im] -= fp["clim"][m - 1][None, :, :]
        flat = arr.reshape(nt_sub, -1)[:, fp["ok"]]
        if params["detrend"]:
            flat = flat - fp["mu_ok"][None, :] - tc_sub[:, None] * fp["sl_ok"][None, :]
        else:
            flat = flat - fp["mu_ok"][None, :]
        flat = np.where(np.isfinite(flat), flat, 0.0)
        if nm == "sst":
            sst_anom_ok = flat
        blocks.append((flat * fp["w"][None, :]) / max(fp["rms"], 1e-12))

    Z = np.hstack(blocks)
    X_eof = Z @ params["E_mat"]
    raw_indices = {k: sst_anom_ok @ w for k, w in params["w_map"].items()}
    return X_eof, raw_indices


def run_strict_split_half_cv(sst, ssh, taux, lat, lon, months, n_eof=14, lat_lim=20.0,
                             fields=("sst", "ssh", "taux"), detrend=True, ridge=1e-2,
                             leads=(3, 6, 9, 12), run_cslim=True):
    """
    Strictly out-of-sample 2-fold split-half cross-validation:
      - Seasonal means, linear trends (if detrend=True), valid masks, field RMS scales,
        joint EOFs, Takahashi (E, C) loadings, LIM/CS-LIM operators, and modal projectors
        are ALL estimated strictly on each training half.
      - Forecasts are verified against untruncated held-out raw SST index anomalies
        (transformed strictly with training-half parameters).
      - Primary skill metric is the 2-fold mean within-fold Pearson correlation (plus
        2-fold mean RMSE), avoiding inter-fold baseline-offset inflation; per-fold r
        and pooled r are also reported for full transparency.
    """
    nt = len(months)
    half = nt // 2
    folds = [(np.arange(0, half), np.arange(half, nt)),
             (np.arange(half, nt), np.arange(0, half))]
    idxs = ("Nino34", "E_idx", "C_idx", "Nino3", "Nino4")
    lim_models = ("Full", "ENSO_only", "ENSO_plus_Slow", "No_ENSO", "Persist")
    cs_models = ("Full_CSLIM", "Floq_ENSO_only", "Floq_ENSO_plus_Slow", "Floq_No_ENSO", "Persist")

    lim_fold_r = {ld: {m: {k: [] for k in idxs} for m in lim_models} for ld in leads}
    lim_fold_rmse = {ld: {m: {k: [] for k in idxs} for m in lim_models} for ld in leads}
    lim_pool_p = {ld: {m: {k: [] for k in idxs} for m in lim_models} for ld in leads}
    lim_pool_t = {ld: {k: [] for k in idxs} for ld in leads}

    cs_fold_r = {m: {k: [] for k in idxs} for m in cs_models}
    cs_fold_rmse = {m: {k: [] for k in idxs} for m in cs_models}
    cs_pool_p = {m: {k: [] for k in idxs} for m in cs_models}
    cs_pool_t = {k: [] for k in idxs}

    for tr_idx, te_idx in folds:
        X_tr, params = fit_joint_eof_preprocess(
            sst, ssh, taux, lat, lon, months, tr_idx,
            n_eof=n_eof, lat_lim=lat_lim, fields=fields, detrend=detrend
        )
        X_te, tgt = transform_with_preprocess(sst, ssh, taux, months, te_idx, params)
        mu_tr = X_tr.mean(axis=0, keepdims=True)
        v_map = params["v_map"]

        l_tr = fit_lim(X_tr, tau=1)
        part_tr = partition_modal_subspaces(l_tr["evals"], l_tr["evecs"])
        PE_t, PS_t = part_tr["P_ENSO"], part_tr["P_slow"]

        for lead in leads:
            G_l = expm(l_tr["L"] * lead)
            X_in = X_te[:-lead] - mu_tr
            pX = {
                "Full": (G_l @ X_in.T).T + mu_tr,
                "ENSO_only": ((PE_t @ G_l) @ X_in.T).T + mu_tr,
                "ENSO_plus_Slow": (((PE_t + PS_t) @ G_l) @ X_in.T).T + mu_tr,
                "No_ENSO": (((np.eye(n_eof) - PE_t) @ G_l) @ X_in.T).T + mu_tr,
            }
            for k in idxs:
                yt = tgt[k][lead:]
                yp_pers = tgt[k][:-lead]
                lim_pool_t[lead][k].append(yt)
                for m in lim_models:
                    yp = yp_pers if m == "Persist" else (pX[m] @ v_map[k])
                    lim_pool_p[lead][m][k].append(yp)
                    lim_fold_r[lead][m][k].append(float(np.corrcoef(yp, yt)[0, 1]))
                    lim_fold_rmse[lead][m][k].append(float(np.sqrt(np.mean((yp - yt) ** 2))))

        if run_cslim:
            cs_tr = fit_cslim_and_floquet(X_tr, months[tr_idx], ridge=ridge)
            Gm_tr = cs_tr["G_months"]
            G6_m, PE_m, PS_m = [], [], []
            for m0 in range(12):
                G6 = np.eye(n_eof)
                for s_i in range(6):
                    G6 = Gm_tr[(m0 + s_i) % 12] @ G6
                G6_m.append(G6)
                Mm = np.eye(n_eof)
                for s_i in range(12):
                    Mm = Gm_tr[(m0 + s_i) % 12] @ Mm
                mv, me = eig(Mm)
                lf_m = np.log(mv.astype(np.complex128)) / 12.0
                om = np.argsort(np.real(lf_m))[::-1]
                fpm = partition_modal_subspaces(lf_m[om], me[:, om])
                PE_m.append(fpm["P_ENSO"])
                PS_m.append(fpm["P_slow"])
            m_te = months[te_idx]
            n_te = len(X_te) - 6
            X_in6 = X_te[:-6] - mu_tr
            pCS = {m: np.empty((n_te, n_eof)) for m in ("Full_CSLIM", "Floq_ENSO_only", "Floq_ENSO_plus_Slow", "Floq_No_ENSO")}
            for t_i in range(n_te):
                m0 = int(m_te[t_i]) - 1
                x0 = X_in6[t_i]
                pCS["Full_CSLIM"][t_i] = G6_m[m0] @ x0 + mu_tr[0]
                pCS["Floq_ENSO_only"][t_i] = G6_m[m0] @ (PE_m[m0] @ x0) + mu_tr[0]
                pCS["Floq_ENSO_plus_Slow"][t_i] = G6_m[m0] @ ((PE_m[m0] + PS_m[m0]) @ x0) + mu_tr[0]
                pCS["Floq_No_ENSO"][t_i] = G6_m[m0] @ ((np.eye(n_eof) - PE_m[m0]) @ x0) + mu_tr[0]
            for k in idxs:
                yt = tgt[k][6:]
                yp_pers = tgt[k][:-6]
                cs_pool_t[k].append(yt)
                for m in cs_models:
                    yp = yp_pers if m == "Persist" else (pCS[m] @ v_map[k])
                    cs_pool_p[m][k].append(yp)
                    cs_fold_r[m][k].append(float(np.corrcoef(yp, yt)[0, 1]))
                    cs_fold_rmse[m][k].append(float(np.sqrt(np.mean((yp - yt) ** 2))))

    cv_skill = {}
    cv_modal_ablation = {}
    for lead in leads:
        lk = f"lead_{lead}mo"
        cv_skill[lk] = {}
        for k in idxs:
            cv_skill[lk][k] = dict(
                LIM_r=round(float(np.mean(lim_fold_r[lead]["Full"][k])), 3),
                persist_r=round(float(np.mean(lim_fold_r[lead]["Persist"][k])), 3),
                LIM_rmse=round(float(np.mean(lim_fold_rmse[lead]["Full"][k])), 3),
                persist_rmse=round(float(np.mean(lim_fold_rmse[lead]["Persist"][k])), 3),
                LIM_fold_r=[round(v, 3) for v in lim_fold_r[lead]["Full"][k]],
                persist_fold_r=[round(v, 3) for v in lim_fold_r[lead]["Persist"][k]],
                LIM_pooled_r=round(float(np.corrcoef(np.concatenate(lim_pool_p[lead]["Full"][k]), np.concatenate(lim_pool_t[lead][k]))[0, 1]), 3),
                persist_pooled_r=round(float(np.corrcoef(np.concatenate(lim_pool_p[lead]["Persist"][k]), np.concatenate(lim_pool_t[lead][k]))[0, 1]), 3),
            )
        if lead in (3, 6, 9):
            cv_modal_ablation[lk] = {
                m: {k: round(float(np.mean(lim_fold_r[lead][m][k])), 3) for k in idxs}
                for m in lim_models
            }
            if lead == 6:
                cv_modal_ablation["lead_6mo_rmse"] = {
                    m: {k: round(float(np.mean(lim_fold_rmse[6][m][k])), 3) for k in idxs}
                    for m in lim_models
                }
                cv_modal_ablation["lead_6mo_pooled_r"] = {
                    m: {k: round(float(np.corrcoef(np.concatenate(lim_pool_p[6][m][k]), np.concatenate(lim_pool_t[6][k]))[0, 1]), 3) for k in idxs}
                    for m in lim_models
                }
                cv_modal_ablation["lead_6mo_fold_r"] = {
                    m: {k: [round(v, 3) for v in lim_fold_r[6][m][k]] for k in idxs}
                    for m in lim_models
                }

    out = dict(
        protocol="strict_training_half_preprocessing_raw_targets",
        detrend=bool(detrend),
        metric="2fold_mean_within_fold_r_and_rmse",
        split_half_cv_skill=cv_skill,
        split_half_cv_modal_ablation=cv_modal_ablation,
    )

    if run_cslim:
        cslim_abl = {
            m: {k: round(float(np.mean(cs_fold_r[m][k])), 3) for k in idxs}
            for m in cs_models
        }
        cslim_abl_details = dict(
            rmse={m: {k: round(float(np.mean(cs_fold_rmse[m][k])), 3) for k in idxs} for m in cs_models},
            fold_r={m: {k: [round(v, 3) for v in cs_fold_r[m][k]] for k in idxs} for m in cs_models},
            pooled_r={m: {k: round(float(np.corrcoef(np.concatenate(cs_pool_p[m][k]), np.concatenate(cs_pool_t[k]))[0, 1]), 3) for k in idxs} for m in cs_models},
        )
        out["cslim_split_half_cv_6mo"] = cslim_abl["Full_CSLIM"]
        out["cslim_split_half_cv_6mo_rmse"] = cslim_abl_details["rmse"]["Full_CSLIM"]
        out["cslim_floquet_cv_ablation_6mo"] = cslim_abl
        out["cslim_floquet_cv_ablation_6mo_details"] = cslim_abl_details

    return out


def verify_zero_leakage_cv(sst, ssh, taux, lat, lon, months, n_eof=14, lat_lim=20.0):
    """
    Canary invariance verification that split-half CV has exact zero leakage:
      1. Replacing all held-out test-half fields with extreme random noise + NaNs leaves
         every training-half preprocessing parameter (clim, mask, mean, trend, RMS scale,
         EOF basis, index loadings) and X_tr bit-for-bit identical (max_diff == 0.0).
      2. Transforming individual test months one at a time matches batch transformation
         to machine precision (< 1e-12), confirming zero cross-time test-half leakage.
    """
    nt = len(months)
    half = nt // 2
    rng = np.random.default_rng(12345)
    max_train_diff = 0.0
    max_single_step_diff = 0.0
    for tr_idx, te_idx in ((np.arange(0, half), np.arange(half, nt)),
                           (np.arange(half, nt), np.arange(0, half))):
        X_clean, p_clean = fit_joint_eof_preprocess(
            sst, ssh, taux, lat, lon, months, tr_idx, n_eof=n_eof, lat_lim=lat_lim, detrend=True
        )
        sst_b, ssh_b, taux_b = sst.copy(), ssh.copy(), taux.copy()
        for arr in (sst_b, ssh_b, taux_b):
            arr[te_idx] = rng.standard_normal(arr[te_idx].shape).astype(arr.dtype) * 1e6
            arr[te_idx[::5], 0, 0] = np.nan
        X_bad, p_bad = fit_joint_eof_preprocess(
            sst_b, ssh_b, taux_b, lat, lon, months, tr_idx, n_eof=n_eof, lat_lim=lat_lim, detrend=True
        )
        max_train_diff = max(
            max_train_diff,
            float(np.max(np.abs(X_clean - X_bad))),
            float(np.max(np.abs(p_clean["E_mat"] - p_bad["E_mat"]))),
        )
        for nm in ("sst", "ssh", "taux"):
            fp1, fp2 = p_clean["field_params"][nm], p_bad["field_params"][nm]
            assert np.array_equal(fp1["ok"], fp2["ok"])
            max_train_diff = max(max_train_diff, abs(fp1["rms"] - fp2["rms"]))
            for key in ("clim", "mu_ok", "sl_ok"):
                ok_f = np.isfinite(fp1[key]) & np.isfinite(fp2[key])
                max_train_diff = max(max_train_diff, float(np.max(np.abs(fp1[key][ok_f] - fp2[key][ok_f]))))
        for k in ("Nino34", "E_idx", "C_idx", "Nino3", "Nino4"):
            max_train_diff = max(
                max_train_diff,
                float(np.max(np.abs(p_clean["v_map"][k] - p_bad["v_map"][k]))),
                float(np.max(np.abs(p_clean["w_map"][k] - p_bad["w_map"][k]))),
            )
        X_te_all, raw_all = transform_with_preprocess(sst, ssh, taux, months, te_idx, p_clean)
        for pos in (0, len(te_idx) // 2, len(te_idx) - 1):
            X_one, raw_one = transform_with_preprocess(sst, ssh, taux, months, [te_idx[pos]], p_clean)
            max_single_step_diff = max(max_single_step_diff, float(np.max(np.abs(X_one[0] - X_te_all[pos]))))
            for k in ("Nino34", "E_idx", "C_idx"):
                max_single_step_diff = max(max_single_step_diff, float(abs(raw_one[k][0] - raw_all[k][pos])))
    return dict(
        canary_max_train_diff=float(max_train_diff),
        single_step_test_max_diff=float(max_single_step_diff),
        passed=bool(max_train_diff == 0.0 and max_single_step_diff < 1e-12),
    )


def compute_optimal_growth(L, target_vec_or_mat, tau=6.0, region_mats=None):
    """
    Compute optimal initial perturbation x0 (unit total EOF norm ||x0||=1) maximizing
    final target norm ||N^{1/2} G(tau) x0||^2 at lead tau months.
    """
    G = expm(L * tau)
    if target_vec_or_mat.ndim == 1:
        # Rank-1 target (e.g. maximizing C-index or E-index at lead tau!)
        g_vec = G.T @ target_vec_or_mat
        amp = float(np.linalg.norm(g_vec))
        x0 = g_vec / max(amp, 1e-12)
        xf = G @ x0
        # Amplification relative to initial target magnitude (or unit norm)
        init_amp = float(abs(np.dot(target_vec_or_mat, x0)))
        fin_amp = float(abs(np.dot(target_vec_or_mat, xf)))
        res = dict(
            opt_gain_per_unit_x0=round(amp, 4),
            init_target_proj=round(init_amp, 4),
            final_target_val=round(fin_amp, 4),
            amp_ratio_final_over_init=round(fin_amp / max(init_amp, 1e-6), 2),
            x0=x0, xf=xf,
        )
    else:
        M = G.T @ target_vec_or_mat @ G
        M = 0.5 * (M + M.T)
        ev, ec = np.linalg.eigh(M)
        idx = np.argsort(ev)[::-1]
        ev, ec = ev[idx], ec[:, idx]
        x0 = ec[:, 0]
        xf = G @ x0
        res = dict(
            max_amplification_sq=round(float(ev[0]), 4),
            max_amplification=round(float(np.sqrt(max(ev[0], 0.0))), 4),
            second_amp=round(float(np.sqrt(max(ev[1], 0.0))), 4),
            x0=x0, xf=xf,
        )

    if region_mats is not None:
        x0 = res["x0"]
        eb = {}
        tot = float(np.dot(x0, x0))
        for k, Mk in region_mats.items():
            eb[k] = round(float(x0 @ Mk @ x0) / max(tot, 1e-12), 4)
        eb["total_offeq"] = round(sum(v for k, v in eb.items() if k.endswith("_offeq")), 4)
        eb["total_eq"] = round(sum(v for k, v in eb.items() if k.endswith("_eq")), 4)
        res["initial_energy_partition"] = eb
    return res


def fit_cslim_and_floquet(X, months, ridge=1e-2):
    """
    Fit harmonic-regularized Cyclostationary LIM:
      x_{t+1} = G(m_t) x_t + xi_t, where G(m) = G0 + Gc1*cos(2pi*m/12) + Gs1*sin(2pi*m/12)
    Avoids 12x overfitting while capturing exact seasonal ENSO phase-locking (spring barrier)!
    Computes exact annual monodromy matrix M = G(12)...G(1) and Floquet exponents lambda_F = ln(mu)/12.
    """
    nt, d = X.shape
    Xc = X - X.mean(axis=0, keepdims=True)
    X_in = Xc[:-1]
    X_out = Xc[1:]
    m_in = months[:-1]
    th = 2.0 * np.pi * (m_in - 1.0) / 12.0
    # Design matrix [x, x*cos, x*sin] -> (nt-1, 3d)
    Phi = np.hstack([X_in, X_in * np.cos(th)[:, None], X_in * np.sin(th)[:, None]])
    # Ridge penalty ONLY on seasonal harmonic blocks to prevent small-sample blowup
    reg = np.zeros(3 * d)
    reg[d:] = ridge * (nt - 1)
    A = Phi.T @ Phi + np.diag(reg)
    W = np.linalg.solve(A, Phi.T @ X_out)  # (3d, d)
    G0 = W[:d, :].T
    Gc = W[d:2 * d, :].T
    Gs = W[2 * d:, :].T

    G_months = []
    for m in range(1, 13):
        thm = 2.0 * np.pi * (m - 1.0) / 12.0
        G_months.append(G0 + Gc * np.cos(thm) + Gs * np.sin(thm))

    # Annual monodromy matrix M = G(12) * ... * G(1)
    M_mono = np.eye(d)
    for Gm in G_months:
        M_mono = Gm @ M_mono
    mu_vals, mu_vecs = eig(M_mono)
    lam_floquet = np.log(mu_vals.astype(np.complex128)) / 12.0
    ord_f = np.argsort(np.real(lam_floquet))[::-1]
    lam_floquet, mu_vals, mu_vecs = lam_floquet[ord_f], mu_vals[ord_f], mu_vecs[:, ord_f]

    # Monthly innovation covariances Q_m
    res = X_out - Phi @ W
    Q_sqrt_m = []
    # Smooth Q_m with 3-month rolling window for stability
    for m in range(1, 13):
        nbrs = [(m - 2) % 12 + 1, m, m % 12 + 1]
        idx = np.isin(m_in, nbrs)
        Qm = (res[idx].T @ res[idx]) / max(idx.sum(), 1)
        evq, ecq = np.linalg.eigh(0.5 * (Qm + Qm.T))
        evq = np.maximum(evq, 1e-10)
        Q_sqrt_m.append(ecq * np.sqrt(evq)[None, :])

    return dict(G_months=G_months, Q_sqrt_m=Q_sqrt_m, M_mono=M_mono, lam_floquet=lam_floquet, mu_vecs=mu_vecs, residuals=res)


def distribution_metrics(E_ts, C_ts, N3_ts, N4_ts, PC1_ts, PC2_ts, months_ts):
    """Compute 6 quantitative CP/EP diversity & nonlinearity diagnostics."""
    def skew(a):
        a = a - np.mean(a)
        s = np.std(a)
        return float(np.mean((a / max(s, 1e-12)) ** 3))

    # Quadratic PC1-PC2 curvature (Takahashi 2011 / Thual & Dewitte 2025): PC2 = a_quad * PC1^2 + b * PC1 + c
    p1 = (PC1_ts - np.mean(PC1_ts)) / max(np.std(PC1_ts), 1e-12)
    p2 = (PC2_ts - np.mean(PC2_ts)) / max(np.std(PC2_ts), 1e-12)
    poly = np.polyfit(p1, p2, 2)
    a_quad = float(poly[0])

    # Warm-vs-cold extreme asymmetry of E (mean top 10% / |mean bottom 10%|)
    q90 = np.percentile(E_ts, 90)
    q10 = np.percentile(E_ts, 10)
    asym_E = float(np.mean(E_ts[E_ts >= q90]) / max(abs(np.mean(E_ts[E_ts <= q10])), 1e-6))

    # Winter phase-locking index: std(NDJ) / std(AMJ) of Nino3.4
    n34 = 0.5 * (N3_ts + N4_ts)
    std_ndj = float(np.std(n34[np.isin(months_ts, (11, 12, 1))]))
    std_amj = float(np.std(n34[np.isin(months_ts, (4, 5, 6))]))
    phase_lock = std_ndj / max(std_amj, 1e-9)

    # NDJ event fraction CP / (CP + EP) using Yeh N3/N4 (max>=0.5, N34>=0.45) and Takahashi E/C (max>=0.8, N34>=0.45)
    # Group consecutive Nov, Dec, Jan
    n_yr = len(E_ts) // 12 - 1
    cp_ec = ep_ec = cp_yeh = ep_yeh = 0
    for y in range(n_yr):
        sl = [12 * y + 10, 12 * y + 11, 12 * (y + 1)]
        e_v = np.mean(E_ts[sl]); c_v = np.mean(C_ts[sl])
        n3_v = np.mean(N3_ts[sl]); n4_v = np.mean(N4_ts[sl]); n34_v = 0.5 * (n3_v + n4_v)
        if n34_v >= 0.45 and max(e_v, c_v) >= 0.80:
            if c_v > e_v: cp_ec += 1
            else: ep_ec += 1
        if n34_v >= 0.45 and max(n3_v, n4_v) >= 0.50:
            if n4_v > n3_v: cp_yeh += 1
            else: ep_yeh += 1

    return dict(
        std_N4_over_N3=round(float(np.std(N4_ts) / max(np.std(N3_ts), 1e-9)), 3),
        var_C_over_E=round(float(np.var(C_ts) / max(np.var(E_ts), 1e-9)), 3),
        CP_frac_EC=round(float(cp_ec / max(cp_ec + ep_ec, 1)), 3),
        CP_frac_Yeh=round(float(cp_yeh / max(cp_yeh + ep_yeh, 1)), 3),
        skew_E=round(skew(E_ts), 3),
        skew_C=round(skew(C_ts), 3),
        skew_N3=round(skew(N3_ts), 3),
        skew_N4=round(skew(N4_ts), 3),
        pc1_pc2_quad_a=round(a_quad, 4),
        warm_cold_asym_E=round(asym_E, 3),
        phase_lock_NDJ_AMJ=round(phase_lock, 3),
    )


def run_ensembles_and_nonlinear_test(st, lim, cslim, months, n_years=10000, dt_sde=0.10, seed=101):
    """
    Run 10,000-yr stochastic ensembles for 4 dynamical hierarchies:
      1. Linear Stationary LIM (full coupled L + additive Q)
      2. Single-Eigenmode-Only Truncated LIM (ONLY leading oscillatory pair, zero non-normal modes!)
      3. Cyclostationary Linear LIM (CS-LIM: seasonal G_m + seasonal additive Q_m)
      4. Nonlinear + State-Dependent Noise CS-LIM (NL-CS-LIM: CS-LIM + data-fitted quadratic
         advection term in leading 4 EOFs + state-dependent WWB noise amplitude (1 + b * clip(N4, -1, 2)))
    """
    d = st["X"].shape[1]
    n_mo = n_years * 12
    burn_mo = 240
    rng = np.random.default_rng(seed)

    def eval_ens(X_sim, m_sim):
        return distribution_metrics(
            X_sim @ st["v_E"], X_sim @ st["v_C"],
            X_sim @ st["v_n3"], X_sim @ st["v_n4"],
            X_sim @ st["v_pc1"], X_sim @ st["v_pc2"], m_sim
        )

    # 1. Stationary Linear LIM (exact monthly discrete transition G1 = expm(L) + exact stationary cov step)
    # Note: Qd = C0 - G1 C0 G1^T preserves the observed data covariance C0 by construction
    # (so var(C)/var(E) ~ 1 in the full linear LIM is a structural identity, NOT a test of diversity;
    # this hierarchy instead isolates seasonality/phase-locking and non-Gaussian skewness/curvature).
    G1 = expm(lim["L"] * 1.0)
    Qd = lim["C0"] - G1 @ lim["C0"] @ G1.T
    evq, ecq = np.linalg.eigh(0.5 * (Qd + Qd.T))
    Qd_sqrt = ecq * np.sqrt(np.maximum(evq, 0.0))[None, :]

    def sim_linear_discrete(G_step, Qs, n_total, rng_local):
        x = np.zeros(d)
        out = np.empty((n_total, d))
        noise = rng_local.standard_normal((n_total, d)) @ Qs.T
        for t in range(n_total):
            x = G_step @ x + noise[t]
            out[t] = x
        return out[burn_mo:]

    X_lin = sim_linear_discrete(G1, Qd_sqrt, n_mo + burn_mo, rng)
    m_ens = np.tile(np.arange(1, 13), n_years)
    met_lin = eval_ens(X_lin, m_ens)

    # 2. Single-ENSO-Subspace-Only Truncated LIM (retains ONLY the interannual ENSO eigenpair;
    #    removes both the slow/decadal mode and faster damped modes' direct and cross-mode contributions,
    #    so it measures the variance carried by the ENSO subspace alone rather than isolating non-normality).
    V = lim["evecs"]
    ev = lim["evals"]
    Vinv = np.linalg.inv(V)
    enso_idx = []
    for i in range(len(ev)):
        im = abs(float(np.imag(ev[i])))
        if im > 1e-4:
            per = 2.0 * np.pi / im
            if 18.0 <= per <= 72.0:
                # Found leading interannual oscillatory ENSO pair
                enso_idx = [i]
                for j in range(i + 1, len(ev)):
                    if abs(ev[j] - np.conj(ev[i])) < 1e-3:
                        enso_idx.append(j)
                        break
                break
    if not enso_idx:
        enso_idx = [0, 1] if abs(np.imag(ev[0])) > 1e-4 else [0]
    P_lead = np.real(V[:, enso_idx] @ Vinv[enso_idx, :])
    G1_single = P_lead @ G1 @ P_lead
    # Project noise strictly onto the leading interannual ENSO eigenmode subspace
    Qd_single = P_lead @ Qd @ P_lead
    evs, ecs = np.linalg.eigh(0.5 * (Qd_single + Qd_single.T))
    Qds_sqrt = ecs * np.sqrt(np.maximum(evs, 0.0))[None, :]
    X_single = sim_linear_discrete(G1_single, Qds_sqrt, n_mo + burn_mo, rng)
    met_single = eval_ens(X_single, m_ens)

    # 3. Cyclostationary Linear LIM (CS-LIM)
    x = np.zeros(d)
    X_cs = np.empty((n_mo + burn_mo, d))
    for t in range(n_mo + burn_mo):
        m_idx = t % 12
        x = cslim["G_months"][m_idx] @ x + cslim["Q_sqrt_m"][m_idx] @ rng.standard_normal(d)
        X_cs[t] = x
    X_cs = X_cs[burn_mo:]
    met_cs = eval_ens(X_cs, m_ens)

    # 4. Data-fitted Quadratic Nonlinearity + State-Dependent Multiplicative Noise on CS-LIM
    # Fit quadratic correction in leading 3 EOFs to CS-LIM 1-step residuals (ridge-regularized + damped cubic stabilizer)
    Xc = st["X"] - st["X"].mean(axis=0, keepdims=True)
    res_cs = cslim["residuals"]  # (nt-1, d)
    k_nl = min(3, d)
    x_in = Xc[:-1, :k_nl]
    # Quadratic monomials of leading k_nl EOFs (k_nl*(k_nl+1)/2 = 6 features, zero-meaned!)
    quad_cols = []
    for i in range(k_nl):
        for j in range(i, k_nl):
            q = x_in[:, i] * x_in[:, j]
            quad_cols.append(q - q.mean())
    Q_feat = np.column_stack(quad_cols)
    # Ridge-regularized fit (prevents any spurious overfitting!)
    lam_r = 0.25 * len(Q_feat) * np.mean(np.var(Q_feat, axis=0))
    B_nl = np.linalg.solve(Q_feat.T @ Q_feat + lam_r * np.eye(Q_feat.shape[1]), Q_feat.T @ res_cs)  # (6, d)
    # Out-of-sample / residual variance check & multiplicative WWB noise slope:
    # Fit log(innovation norm) vs Nino4/WWP SST (captures westerly wind burst state dependence!)
    n4_in = Xc[:-1] @ st["v_n4"]
    res_after_q = res_cs - Q_feat @ B_nl
    res_norm = np.linalg.norm(res_after_q, axis=1)
    res_norm_rel = res_norm / max(np.mean(res_norm), 1e-9)
    # Linear slope of relative noise amplitude vs Nino4 SST (capped conservatively at [0, 0.45])
    b_mult = float(np.clip(np.polyfit(n4_in, res_norm_rel, 1)[0], 0.0, 0.45))
    # Re-estimate monthly Q_sqrt on normalized residuals
    m_in = months[:-1]
    scale_in = np.clip(1.0 + b_mult * np.clip(n4_in, -1.5, 2.5), 0.45, 2.2)
    res_stdzd = res_after_q / scale_in[:, None]
    Q_nl_sqrt_m = []
    for m in range(1, 13):
        nbrs = [(m - 2) % 12 + 1, m, m % 12 + 1]
        idx = np.isin(m_in, nbrs)
        Qm = (res_stdzd[idx].T @ res_stdzd[idx]) / max(idx.sum(), 1)
        evq, ecq = np.linalg.eigh(0.5 * (Qm + Qm.T))
        Q_nl_sqrt_m.append(ecq * np.sqrt(np.maximum(evq, 1e-10))[None, :])

    # Zero-mean centering constants for quadratic monomials during simulation
    q_means = np.array([np.mean(x_in[:, i] * x_in[:, j]) for i in range(k_nl) for j in range(i, k_nl)])
    # Also compute gentle cubic stability bound matching max observed norm (prevents rare blowup in 10,000-yr run)
    r_obs_max = float(np.percentile(np.linalg.norm(Xc, axis=1), 99)) * 1.6

    x = np.zeros(d)
    X_nl = np.empty((n_mo + burn_mo, d))
    for t in range(n_mo + burn_mo):
        m_idx = t % 12
        # Quadratic features
        qf = np.array([x[i] * x[j] for i in range(k_nl) for j in range(i, k_nl)]) - q_means
        n4_v = float(np.dot(st["v_n4"], x))
        mult = float(np.clip(1.0 + b_mult * np.clip(n4_v, -1.5, 2.5), 0.45, 2.2))
        x_next = cslim["G_months"][m_idx] @ x + (qf @ B_nl) + mult * (Q_nl_sqrt_m[m_idx] @ rng.standard_normal(d))
        # Soft cubic saturation strictly above 1.6x max observed norm
        rn = float(np.linalg.norm(x_next))
        if rn > r_obs_max:
            x_next *= r_obs_max / rn
        x = x_next
        X_nl[t] = x
    X_nl = X_nl[burn_mo:]
    met_nl = eval_ens(X_nl, m_ens)

    # Observed distribution metrics
    met_obs = eval_ens(Xc, months)

    # Ensemble length convergence check (2000 yr vs 10000 yr on Linear LIM & NL-CS-LIM)
    met_nl_2k = eval_ens(X_nl[:24000], m_ens[:24000])
    met_lin_2k = eval_ens(X_lin[:24000], m_ens[:24000])

    # Non-parametric CS-LIM innovation audit & 4-way nonlinear ablation (using independent RNG so above stays invariant)
    def _sk(a):
        a = a - np.mean(a)
        return float(np.mean((a / max(np.std(a), 1e-12)) ** 3))

    res_E = res_cs @ st["v_E"]; res_C = res_cs @ st["v_C"]
    n34_in = Xc[:-1] @ st["v_n34"]
    w_m = n34_in > 0.5; c_m = ~w_m
    innov_audit = dict(
        all_skew_xi_E=round(_sk(res_E), 3), all_skew_xi_C=round(_sk(res_C), 3),
        warm_n=int(w_m.sum()), warm_std_xi_E=round(float(np.std(res_E[w_m])), 3), warm_skew_xi_E=round(_sk(res_E[w_m]), 3),
        else_n=int(c_m.sum()), else_std_xi_E=round(float(np.std(res_E[c_m])), 3), else_skew_xi_E=round(_sk(res_E[c_m]), 3),
    )

    pools_all = [res_cs[np.isin(m_in, [(m - 2) % 12 + 1, m, m % 12 + 1])] for m in range(1, 13)]
    pools_warm = [res_cs[np.isin(m_in, [(m - 2) % 12 + 1, m, m % 12 + 1]) & w_m] for m in range(1, 13)]
    pools_warm = [p if len(p) >= 8 else res_cs[w_m] for p in pools_warm]
    pools_else = [res_cs[np.isin(m_in, [(m - 2) % 12 + 1, m, m % 12 + 1]) & c_m] for m in range(1, 13)]

    def _sim_abl(mode_tag, seed_a):
        rng_a = np.random.default_rng(seed_a)
        xa = np.zeros(d); Xa = np.empty((n_mo + burn_mo, d))
        r_cap = r_obs_max * 1.125
        for t in range(n_mo + burn_mo):
            mi = t % 12
            if mode_tag == "quad_only":
                qf = np.array([xa[i] * xa[j] for i in range(k_nl) for j in range(i, k_nl)]) - q_means
                xn = cslim["G_months"][mi] @ xa + (qf @ B_nl) + cslim["Q_sqrt_m"][mi] @ rng_a.standard_normal(d)
            elif mode_tag == "mult_only":
                n4_v = float(np.dot(st["v_n4"], xa))
                mult_a = float(np.clip(1.0 + b_mult * np.clip(n4_v, -1.5, 2.5), 0.45, 2.2))
                xn = cslim["G_months"][mi] @ xa + mult_a * (Q_nl_sqrt_m[mi] @ rng_a.standard_normal(d))
            elif mode_tag == "emp_innov":
                pool = pools_all[mi]
                xn = cslim["G_months"][mi] @ xa + pool[rng_a.integers(0, len(pool))]
            else:  # regime_innov
                pool = pools_warm[mi] if float(np.dot(st["v_n34"], xa)) > 0.5 else pools_else[mi]
                xn = cslim["G_months"][mi] @ xa + pool[rng_a.integers(0, len(pool))]
            rn_a = float(np.linalg.norm(xn))
            if rn_a > r_cap:
                xn *= r_cap / rn_a
            xa = xn; Xa[t] = xa
        return eval_ens(Xa[burn_mo:], m_ens)

    nl_ablation = dict(
        cslim_quad_only_10kyr=_sim_abl("quad_only", 301),
        cslim_mult_only_10kyr=_sim_abl("mult_only", 302),
        cslim_emp_innov_10kyr=_sim_abl("emp_innov", 303),
        cslim_regime_innov_10kyr=_sim_abl("regime_innov", 304),
        cslim_residual_audit=innov_audit,
    )

    return dict(
        observed=met_obs,
        linear_LIM_10kyr=met_lin,
        single_mode_only_10kyr=met_single,
        cslim_linear_10kyr=met_cs,
        nl_cslim_multnoise_10kyr=met_nl,
        nl_mechanism_ablation=nl_ablation,
        fitted_mult_noise_slope_b_per_K=round(b_mult, 4),
        ensemble_conv_2kyr_vs_10kyr=dict(
            lin_2k_skewE=met_lin_2k["skew_E"], lin_10k_skewE=met_lin["skew_E"],
            lin_2k_varCE=met_lin_2k["var_C_over_E"], lin_10k_varCE=met_lin["var_C_over_E"],
            nl_2k_skewE=met_nl_2k["skew_E"], nl_10k_skewE=met_nl["skew_E"],
            nl_2k_quadA=met_nl_2k["pc1_pc2_quad_a"], nl_10k_quadA=met_nl["pc1_pc2_quad_a"],
        ),
    )


def analyze_coupled_dataset(sst, ssh, taux, lat, lon, years, months, label, n_eof_primary=14):
    # 1. EOF-truncation convergence (N_EOF = 6 -> 10 -> 14 -> 18, running one step beyond relied-upon 14!)
    eof_conv = []
    primary_pack = None
    for ne in (6, 10, 14, 18):
        st = build_joint_eof_state(sst, ssh, taux, lat, lon, months, n_eof=ne, lat_lim=20.0)
        lim = fit_lim(st["X"], tau=1)
        modes = extract_eigenmodes_summary(lim["evals"], lim["evecs"], st["v_E"], st["v_C"], top_k=4)
        opt_C = compute_optimal_growth(lim["L"], st["v_C"], tau=6.0, region_mats=st["region_mats"])
        opt_E = compute_optimal_growth(lim["L"], st["v_E"], tau=6.0, region_mats=st["region_mats"])
        # Cosine similarity between optimal CP and optimal EP initial triggers
        cos_CE = float(abs(np.dot(opt_C["x0"], opt_E["x0"])))
        eof_conv.append(dict(
            n_eof=ne, var_exp_pct=round(st["var_exp_cum"] * 100.0, 2),
            neg_q_frac=round(lim["neg_q_frac"], 4),
            mode1=modes[0], mode2=modes[1] if len(modes) > 1 else None,
            opt_CP_gain6=opt_C["opt_gain_per_unit_x0"],
            opt_EP_gain6=opt_E["opt_gain_per_unit_x0"],
            opt_CP_offeq_frac=opt_C["initial_energy_partition"]["total_offeq"],
            opt_EP_offeq_frac=opt_E["initial_energy_partition"]["total_offeq"],
            cos_CP_EP_triggers=round(cos_CE, 3),
        ))
        if ne == n_eof_primary:
            primary_pack = (st, lim, modes)

    st, lim, modes = primary_pack

    # 2. Penland-Sardeshmukh tau-test (tau = 1, 2, 3, 4, 6 mo)
    tau_test = []
    for tau in (1, 2, 3, 4, 6):
        lt = fit_lim(st["X"], tau=tau)
        mt = extract_eigenmodes_summary(lt["evals"], lt["evecs"], st["v_E"], st["v_C"], top_k=3)
        # Forecast skill of L(tau=1) at lag tau vs actual C(tau)
        G_pred = expm(lim["L"] * tau)
        X_pred = (G_pred @ st["X"][:-tau].T).T
        X_true = st["X"][tau:]
        r_n34 = float(np.corrcoef(X_pred @ st["v_n34"], X_true @ st["v_n34"])[0, 1])
        r_E = float(np.corrcoef(X_pred @ st["v_E"], X_true @ st["v_E"])[0, 1])
        r_C = float(np.corrcoef(X_pred @ st["v_C"], X_true @ st["v_C"])[0, 1])
        # Also record basis-invariant A_NN and ||P_ENSO||_2 for tau=1..3 stability
        p_t = partition_modal_subspaces(lt["evals"], lt["evecs"]) if tau <= 3 else None
        ann_t = None
        if tau <= 3:
            c_iso_t = solve_continuous_lyapunov(lt["L"], -np.eye(st["X"].shape[1]))
            ann_t = round(float(np.trace(c_iso_t)) / float(np.sum(1.0 / (-2.0 * np.real(lt["evals"])))), 3)
        tau_test.append(dict(
            tau_mo=tau, neg_q_frac=round(lt["neg_q_frac"], 4),
            mode1_tau_d=mt[0]["tau_damp_mo"], mode1_period=mt[0]["period_mo"],
            mode2_tau_d=mt[1]["tau_damp_mo"] if len(mt) > 1 else None,
            mode2_period=mt[1]["period_mo"] if len(mt) > 1 else None,
            norm_P_ENSO=p_t["norm_P_ENSO"] if p_t is not None else None,
            A_NN=ann_t,
            insample_r_N34=round(r_n34, 3), insample_r_E=round(r_E, 3), insample_r_C=round(r_C, 3),
        ))

    # 3. Strictly out-of-sample split-half cross-validation (all preprocessing—seasonal means,
    #    linear trends, valid masks, field RMS scales, joint EOFs, and Takahashi E/C loadings—
    #    estimated strictly on each training half; verified on untruncated held-out raw targets)
    nt = st["X"].shape[0]
    strict_cv_3f = run_strict_split_half_cv(
        sst, ssh, taux, lat, lon, months,
        n_eof=n_eof_primary, lat_lim=20.0, fields=("sst", "ssh", "taux"),
        detrend=True, ridge=1e-2, leads=(3, 6, 9, 12), run_cslim=True,
    )
    cv_skill = strict_cv_3f["split_half_cv_skill"]
    cv_modal_ablation = strict_cv_3f["split_half_cv_modal_ablation"]
    # Sensitivity check: strictly training-half seasonal means/scales/EOFs/loadings WITHOUT
    # extrapolating 23-25 yr linear trends across split halves
    strict_cv_nodetrend = run_strict_split_half_cv(
        sst, ssh, taux, lat, lon, months,
        n_eof=n_eof_primary, lat_lim=20.0, fields=("sst", "ssh", "taux"),
        detrend=False, ridge=1e-2, leads=(6,), run_cslim=True,
    )
    zero_leakage_check = verify_zero_leakage_cv(
        sst, ssh, taux, lat, lon, months, n_eof=n_eof_primary, lat_lim=20.0
    )
    split_half_cv_nodetrend_6mo = dict(
        lim_ablation_6mo=strict_cv_nodetrend["split_half_cv_modal_ablation"]["lead_6mo"],
        cslim_6mo=strict_cv_nodetrend["cslim_split_half_cv_6mo"],
        cslim_6mo_rmse=strict_cv_nodetrend["cslim_split_half_cv_6mo_rmse"],
        cslim_floquet_ablation_6mo=strict_cv_nodetrend["cslim_floquet_cv_ablation_6mo"],
    )

    # 3b. Exact basis-invariant modal subspace partition & 6-way stationary covariance decomposition
    modal_part = partition_modal_subspaces(lim["evals"], lim["evecs"])
    modal_var_decomp = compute_modal_variance_decomposition(
        lim["C0"], modal_part,
        dict(E=st["v_E"], C=st["v_C"], Nino3=st["v_n3"], Nino4=st["v_n4"])
    )
    modal_nonorthogonality = dict(
        norm_P_ENSO=modal_part["norm_P_ENSO"],
        norm_P_slow=modal_part["norm_P_slow"],
        norm_P_damp=modal_part["norm_P_damp"],
        projector_sum_err=modal_part["projector_sum_err"],
    )

    # 3c. Basis-invariant isotropic white-noise non-normal variance amplification A_NN & Petermann factors
    # Under Q = I, any normal operator with eigenvalues {lam_k} has exact trace sum(-1/(2*Re(lam_k)));
    # A_NN = tr(C_I) / tr_normal_I >= 1 with equality iff L is normal (100% basis- and ordering-invariant!).
    ev_l, V_l = lim["evals"], lim["evecs"]
    V_unit = V_l / np.linalg.norm(V_l, axis=0, keepdims=True)
    U_H = np.linalg.inv(V_unit)
    petermann_all = np.sum(np.abs(U_H) ** 2, axis=1)
    C_iso = solve_continuous_lyapunov(lim["L"], -np.eye(len(ev_l)))
    tr_norm_iso = float(np.sum(1.0 / (-2.0 * np.real(ev_l))))
    vE_iso = float(st["v_E"] @ C_iso @ st["v_E"])
    vC_iso = float(st["v_C"] @ C_iso @ st["v_C"])
    enso_i0 = modal_part["enso_idx"][0]
    slow_idxs = [g["idx"][0] for g in modal_part["groups"] if g["idx"] != modal_part["enso_idx"] and g["td"] >= 10.0]
    white_noise_nn = dict(
        A_NN_tr_Ciso_over_normal=round(float(np.trace(C_iso)) / tr_norm_iso, 3),
        var_iso_C_over_E=round(vC_iso / max(vE_iso, 1e-12), 3),
        petermann_K_ENSO=round(float(petermann_all[enso_i0]), 2),
        petermann_K_slow=round(float(petermann_all[slow_idxs[0]]), 2) if slow_idxs else None,
    )

    # 4. 24-month block-bootstrap 95% CIs on leading eigenmodes (B=500 fast, deterministic)
    rng = np.random.default_rng(77)
    b_len = 24
    n_b = 500
    n_blocks = int(np.ceil(nt / b_len))
    m1_td, m1_per, m2_td, n_osc_boot, n_interann_boot = [], [], [], [], []
    enso_td_boot, enso_per_boot = [], []
    two_mode_12_96_pairs = []
    n_two_has_slow_gt72 = 0
    n_two_has_fast_lt18 = 0
    thresh_grid_counts = {
        f"td{int(tc)}_T{lo}_{hi}": [0, 0, 0]
        for tc in (6.0, 8.0, 10.0)
        for (lo, hi) in ((18, 72), (12, 96))
    }
    for _ in range(n_b):
        starts = rng.integers(0, nt - b_len, size=n_blocks)
        # Preserve sequential pairs inside each 24-mo block for lag-1 covariance!
        X0_l, X1_l = [], []
        for s in starts:
            seg = st["X"][s:s + b_len]
            X0_l.append(seg[:-1]); X1_l.append(seg[1:])
        X0_b = np.vstack(X0_l); X1_b = np.vstack(X1_l)
        X0_b -= X0_b.mean(axis=0, keepdims=True)
        X1_b -= X1_b.mean(axis=0, keepdims=True)
        C0_b = (X0_b.T @ X0_b) / len(X0_b)
        C1_b = (X1_b.T @ X0_b) / len(X0_b)
        try:
            Lb = np.real(logm(C1_b @ np.linalg.inv(C0_b)))
            evb, ecb = eig(Lb)
            ordb = np.argsort(np.real(evb))[::-1]
            mb = extract_eigenmodes_summary(evb[ordb], ecb[:, ordb], top_k=6)
            m1_td.append(mb[0]["tau_damp_mo"])
            if mb[0]["period_mo"] is not None:
                m1_per.append(mb[0]["period_mo"])
            if len(mb) > 1:
                m2_td.append(mb[1]["tau_damp_mo"])
            m_12_96 = [m for m in mb[:5] if m["oscillatory"] and m["tau_damp_mo"] >= 8.0 and m["period_mo"] and 12.0 <= m["period_mo"] <= 96.0]
            n_osc_boot.append(len(m_12_96))
            interann = [m for m in mb[:5] if m["oscillatory"] and m["tau_damp_mo"] >= 8.0 and m["period_mo"] and 18.0 <= m["period_mo"] <= 72.0]
            n_interann_boot.append(len(interann))
            for tc in (6.0, 8.0, 10.0):
                for (lo, hi) in ((18, 72), (12, 96)):
                    cnt_g = sum(1 for m in mb if m["oscillatory"] and m["tau_damp_mo"] >= tc and m["period_mo"] and lo <= m["period_mo"] <= hi)
                    thresh_grid_counts[f"td{int(tc)}_T{lo}_{hi}"][min(cnt_g, 2)] += 1
            if len(m_12_96) >= 2:
                pers = sorted(m["period_mo"] for m in m_12_96)
                two_mode_12_96_pairs.append(pers)
                if any(p > 72.0 for p in pers):
                    n_two_has_slow_gt72 += 1
                if any(p < 18.0 for p in pers):
                    n_two_has_fast_lt18 += 1
            if interann:
                enso_td_boot.append(interann[0]["tau_damp_mo"])
                enso_per_boot.append(interann[0]["period_mo"])
        except Exception:
            continue

    thresh_grid = {}
    for gk, gv in thresh_grid_counts.items():
        gtot = max(sum(gv), 1)
        thresh_grid[gk] = dict(frac_zero=round(gv[0] / gtot, 3), frac_one=round(gv[1] / gtot, 3), frac_two_plus=round(gv[2] / gtot, 3))

    n_two_96 = len(two_mode_12_96_pairs)
    two_breakdown = dict(
        n_two_or_more_12_96mo=n_two_96,
        n_with_slow_gt_72mo=n_two_has_slow_gt72,
        frac_with_slow_gt_72mo=round(n_two_has_slow_gt72 / max(n_two_96, 1), 3) if n_two_96 else 0.0,
        n_with_fast_lt_18mo=n_two_has_fast_lt18,
        n_both_in_18_72mo=int(np.sum(np.array(n_interann_boot) >= 2)),
        shorter_period_median_mo=round(float(np.median([p[0] for p in two_mode_12_96_pairs])), 1) if n_two_96 else None,
        shorter_period_iqr_mo=[round(float(np.percentile([p[0] for p in two_mode_12_96_pairs], 25)), 1),
                               round(float(np.percentile([p[0] for p in two_mode_12_96_pairs], 75)), 1)] if n_two_96 else [None, None],
        longer_period_median_mo=round(float(np.median([p[-1] for p in two_mode_12_96_pairs])), 1) if n_two_96 else None,
        longer_period_iqr_mo=[round(float(np.percentile([p[-1] for p in two_mode_12_96_pairs], 25)), 1),
                              round(float(np.percentile([p[-1] for p in two_mode_12_96_pairs], 75)), 1)] if n_two_96 else [None, None],
    )

    # 4b. Bootstrap block-length sensitivity (b_len = 12, 24, 36 mo; B=500) at tau_d >= 8 mo
    block_len_sens = {}
    for bl_test in (12, 24, 36):
        rng_bl = np.random.default_rng(77)
        nb_bl = int(np.ceil(nt / bl_test))
        c72_l, c96_l = [], []
        for _ in range(n_b):
            st_bl = rng_bl.integers(0, nt - bl_test, size=nb_bl)
            X0_bl = np.vstack([st["X"][s:s + bl_test - 1] for s in st_bl])
            X1_bl = np.vstack([st["X"][s + 1:s + bl_test] for s in st_bl])
            X0_bl -= X0_bl.mean(axis=0, keepdims=True)
            X1_bl -= X1_bl.mean(axis=0, keepdims=True)
            try:
                Lb_bl = np.real(logm((X1_bl.T @ X0_bl / len(X0_bl)) @ np.linalg.inv(X0_bl.T @ X0_bl / len(X0_bl))))
                ev_bl, ec_bl = eig(Lb_bl); ord_bl = np.argsort(np.real(ev_bl))[::-1]
                mb_bl = extract_eigenmodes_summary(ev_bl[ord_bl], ec_bl[:, ord_bl], top_k=5)
                c72_l.append(sum(1 for m in mb_bl if m["oscillatory"] and m["tau_damp_mo"] >= 8.0 and m["period_mo"] and 18.0 <= m["period_mo"] <= 72.0))
                c96_l.append(sum(1 for m in mb_bl if m["oscillatory"] and m["tau_damp_mo"] >= 8.0 and m["period_mo"] and 12.0 <= m["period_mo"] <= 96.0))
            except Exception:
                continue
        c72_a, c96_a = np.array(c72_l), np.array(c96_l)
        block_len_sens[f"block_{bl_test}mo"] = dict(
            w18_72=dict(frac_zero=round(float(np.mean(c72_a == 0)), 3), frac_one=round(float(np.mean(c72_a == 1)), 3), frac_two_plus=round(float(np.mean(c72_a >= 2)), 3)),
            w12_96=dict(frac_zero=round(float(np.mean(c96_a == 0)), 3), frac_one=round(float(np.mean(c96_a == 1)), 3), frac_two_plus=round(float(np.mean(c96_a >= 2)), 3)),
        )

    boot_modes = dict(
        n_boot_ok=len(m1_td),
        mode1_tau_damp_ci95=[round(float(np.percentile(m1_td, 2.5)), 2), round(float(np.percentile(m1_td, 97.5)), 2)],
        mode1_period_ci95=[round(float(np.percentile(m1_per, 2.5)), 2), round(float(np.percentile(m1_per, 97.5)), 2)] if m1_per else [None, None],
        mode2_tau_damp_ci95=[round(float(np.percentile(m2_td, 2.5)), 2), round(float(np.percentile(m2_td, 97.5)), 2)] if m2_td else [None, None],
        enso_band_tau_damp_ci95=[round(float(np.percentile(enso_td_boot, 2.5)), 2), round(float(np.percentile(enso_td_boot, 97.5)), 2)] if enso_td_boot else [None, None],
        enso_band_period_ci95=[round(float(np.percentile(enso_per_boot, 2.5)), 2), round(float(np.percentile(enso_per_boot, 97.5)), 2)] if enso_per_boot else [None, None],
        frac_zero_osc_mode_12_96mo=round(float(np.mean(np.array(n_osc_boot) == 0)), 3),
        frac_single_osc_mode_12_96mo=round(float(np.mean(np.array(n_osc_boot) == 1)), 3),
        frac_two_osc_modes_12_96mo=round(float(np.mean(np.array(n_osc_boot) >= 2)), 3),
        frac_zero_interannual_ENSO_18_72mo=round(float(np.mean(np.array(n_interann_boot) == 0)), 3),
        frac_single_interannual_ENSO_18_72mo=round(float(np.mean(np.array(n_interann_boot) == 1)), 3),
        frac_two_interannual_ENSO_18_72mo=round(float(np.mean(np.array(n_interann_boot) >= 2)), 3),
        two_mode_12_96_breakdown=two_breakdown,
        threshold_sensitivity_grid=thresh_grid,
        block_length_sensitivity=block_len_sens,
    )

    # 5. Optimal non-normal growth singular vectors & modal trajectory decomposition at tau = 6 and 9 months
    P_E, P_S, P_D = modal_part["P_ENSO"], modal_part["P_slow"], modal_part["P_damp"]
    opt_growth = {}
    for tau in (6.0, 9.0):
        G_tau = expm(lim["L"] * tau)
        opt_sst = compute_optimal_growth(lim["L"], st["N_sst"], tau=tau, region_mats=st["region_mats"])
        opt_C = compute_optimal_growth(lim["L"], st["v_C"], tau=tau, region_mats=st["region_mats"])
        opt_E = compute_optimal_growth(lim["L"], st["v_E"], tau=tau, region_mats=st["region_mats"])
        # Modal trajectory decomposition of opt_CP and opt_EP (t=0 -> t=tau)
        def modal_traj(x0, w_targ):
            return dict(
                init_norm_ENSO=round(float(np.linalg.norm(P_E @ x0)), 3),
                init_norm_nonENSO=round(float(np.linalg.norm((np.eye(len(x0)) - P_E) @ x0)), 3),
                t0_ENSO=round(float(w_targ @ P_E @ x0), 3),
                t0_slow=round(float(w_targ @ P_S @ x0), 3),
                t0_damp=round(float(w_targ @ P_D @ x0), 3),
                t0_total=round(float(w_targ @ x0), 3),
                tf_ENSO=round(float(w_targ @ G_tau @ P_E @ x0), 3),
                tf_slow=round(float(w_targ @ G_tau @ P_S @ x0), 3),
                tf_damp=round(float(w_targ @ G_tau @ P_D @ x0), 3),
                tf_total=round(float(w_targ @ G_tau @ x0), 3),
            )
        # Normal-mode upper bound for general amplification
        norm_bnd = float(np.exp(np.max(np.real(lim["evals"])) * tau))
        # Real observed onset projections & modal composites (6 or 9 mo before NDJ peak of CP vs EP events!)
        E_ts = st["X"] @ st["v_E"]; C_ts = st["X"] @ st["v_C"]; N34_ts = st["X"] @ st["v_n34"]
        uyrs = sorted(set(int(y) for y in years))
        ym_map = {(int(y), int(m)): i for i, (y, m) in enumerate(zip(years, months))}
        proj_cp_onto_optC, proj_cp_onto_optE = [], []
        proj_ep_onto_optC, proj_ep_onto_optE = [], []
        proj_oth_onto_optC, proj_oth_onto_optE = [], []
        cp_x0_list, cp_xpk_list, ep_x0_list, ep_xpk_list = [], [], [], []
        lead_i = int(tau)
        for y in uyrs:
            idxs = [ym_map.get((y, 11)), ym_map.get((y, 12)), ym_map.get((y + 1, 1))]
            if any(i is None for i in idxs):
                continue
            i_pk = idxs[1]  # Dec Y
            if i_pk - lead_i < 0:
                continue
            x_pre = st["X"][i_pk - lead_i]
            x_pk = st["X"][i_pk]
            x_pre_u = x_pre / max(np.linalg.norm(x_pre), 1e-12)
            pC = float(np.dot(x_pre_u, opt_C["x0"]))
            pE = float(np.dot(x_pre_u, opt_E["x0"]))
            e_v = float(np.mean(E_ts[idxs])); c_v = float(np.mean(C_ts[idxs])); n34_v = float(np.mean(N34_ts[idxs]))
            if n34_v < 0.45 or max(e_v, c_v) < 0.80:
                proj_oth_onto_optC.append(pC); proj_oth_onto_optE.append(pE)
                continue
            if c_v > e_v:
                proj_cp_onto_optC.append(pC); proj_cp_onto_optE.append(pE)
                cp_x0_list.append(x_pre); cp_xpk_list.append(x_pk)
            else:
                proj_ep_onto_optC.append(pC); proj_ep_onto_optE.append(pE)
                ep_x0_list.append(x_pre); ep_xpk_list.append(x_pk)

        # Formal permutation significance of observed CP onset projections
        p_cp_paired = p_cp_vs_oth = None
        if len(proj_cp_onto_optC) >= 3:
            rng_p = np.random.default_rng(42)
            cp_diff = np.array(proj_cp_onto_optC) - np.array(proj_cp_onto_optE)
            obs_d = float(np.mean(cp_diff))
            signs = rng_p.choice([-1.0, 1.0], size=(20000, len(cp_diff)))
            p_cp_paired = round(float((np.sum(np.abs(np.mean(signs * cp_diff[None, :], axis=1)) >= abs(obs_d) - 1e-12) + 1) / 20001), 4)
            if len(proj_oth_onto_optC) >= 3:
                comb_c = np.concatenate([proj_cp_onto_optC, proj_oth_onto_optC])
                n1_c = len(proj_cp_onto_optC)
                obs_mc = float(np.mean(proj_cp_onto_optC) - np.mean(proj_oth_onto_optC))
                cnt_c = 0
                for _ in range(10000):
                    pm_c = rng_p.permutation(comb_c)
                    if abs(np.mean(pm_c[:n1_c]) - np.mean(pm_c[n1_c:])) >= abs(obs_mc) - 1e-12:
                        cnt_c += 1
                p_cp_vs_oth = round(float((cnt_c + 1) / 10001), 4)

        def obs_modal_comp(x0_l, xpk_l, w_targ):
            if not x0_l:
                return None
            x0m = np.mean(x0_l, axis=0); xpkm = np.mean(xpk_l, axis=0)
            return dict(
                n_events=len(x0_l),
                onset_ENSO=round(float(w_targ @ P_E @ x0m), 3),
                onset_slow=round(float(w_targ @ P_S @ x0m), 3),
                onset_damp=round(float(w_targ @ P_D @ x0m), 3),
                onset_total=round(float(w_targ @ x0m), 3),
                lim_fcs_ENSO=round(float(w_targ @ G_tau @ P_E @ x0m), 3),
                lim_fcs_slow=round(float(w_targ @ G_tau @ P_S @ x0m), 3),
                lim_fcs_damp=round(float(w_targ @ G_tau @ P_D @ x0m), 3),
                lim_fcs_total=round(float(w_targ @ G_tau @ x0m), 3),
                obs_dec_ENSO=round(float(w_targ @ P_E @ xpkm), 3),
                obs_dec_slow=round(float(w_targ @ P_S @ xpkm), 3),
                obs_dec_damp=round(float(w_targ @ P_D @ xpkm), 3),
                obs_dec_total=round(float(w_targ @ xpkm), 3),
            )

        opt_growth[f"tau_{int(tau)}mo"] = dict(
            general_SST_max_amp=opt_sst["max_amplification"],
            general_SST_second_amp=opt_sst["second_amp"],
            normal_upper_bound=round(norm_bnd, 3),
            nonnormal_amp_ratio=round(opt_sst["max_amplification"] / max(norm_bnd, 1e-6), 3),
            opt_CP_gain=opt_C["opt_gain_per_unit_x0"],
            opt_CP_amp_final_over_init=opt_C["amp_ratio_final_over_init"],
            opt_CP_init_energy=opt_C["initial_energy_partition"],
            opt_CP_modal_traj=modal_traj(opt_C["x0"], st["v_C"]),
            opt_EP_gain=opt_E["opt_gain_per_unit_x0"],
            opt_EP_amp_final_over_init=opt_E["amp_ratio_final_over_init"],
            opt_EP_init_energy=opt_E["initial_energy_partition"],
            opt_EP_modal_traj=modal_traj(opt_E["x0"], st["v_E"]),
            cos_sim_optCP_optEP_triggers=round(float(np.dot(opt_C["x0"], opt_E["x0"])), 3),
            obs_precursor_proj=dict(
                n_CP=len(proj_cp_onto_optC), n_EP=len(proj_ep_onto_optE),
                CP_events_mean_proj_optCP=round(float(np.mean(proj_cp_onto_optC)), 3) if proj_cp_onto_optC else None,
                CP_events_mean_proj_optEP=round(float(np.mean(proj_cp_onto_optE)), 3) if proj_cp_onto_optE else None,
                nonElNino_mean_proj_optCP=round(float(np.mean(proj_oth_onto_optC)), 3) if proj_oth_onto_optC else None,
                CP_paired_perm_p_optCP_vs_optEP=p_cp_paired,
                CP_vs_nonElNino_perm_p_optCP=p_cp_vs_oth,
                EP_events_mean_proj_optCP=round(float(np.mean(proj_ep_onto_optC)), 3) if proj_ep_onto_optC else None,
                EP_events_mean_proj_optEP=round(float(np.mean(proj_ep_onto_optE)), 3) if proj_ep_onto_optE else None,
            ),
            obs_onset_modal_decomp=dict(
                CP_C_idx=obs_modal_comp(cp_x0_list, cp_xpk_list, st["v_C"]),
                EP_E_idx=obs_modal_comp(ep_x0_list, ep_xpk_list, st["v_E"]),
            ),
        )

    # 6. Cyclostationary LIM (CS-LIM) + Floquet spectrum + Floquet modal partition + 10,000-yr stochastic ensembles
    cslim = fit_cslim_and_floquet(st["X"], months, ridge=1e-2)
    floquet_modes = extract_eigenmodes_summary(cslim["lam_floquet"], cslim["mu_vecs"], st["v_E"], st["v_C"], top_k=4)
    floquet_part = partition_modal_subspaces(cslim["lam_floquet"], cslim["mu_vecs"])
    floquet_var_decomp = compute_modal_variance_decomposition(
        lim["C0"], floquet_part,
        dict(E=st["v_E"], C=st["v_C"], Nino3=st["v_n3"], Nino4=st["v_n4"])
    )
    floquet_nonorthogonality = dict(
        norm_P_ENSO=floquet_part["norm_P_ENSO"],
        norm_P_slow=floquet_part["norm_P_slow"],
        norm_P_damp=floquet_part["norm_P_damp"],
        projector_sum_err=floquet_part["projector_sum_err"],
    )
    # 6b. Seasonally resolved CS-LIM optimal growth by target month (Jan..Dec) & CS-LIM 6-mo split-half CV
    m_names = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"]
    cslim_seasonal_opt = {}
    for tau_s in (6, 9):
        gE_m, gC_m = [], []
        for m_targ in range(1, 13):
            G_seq = np.eye(st["X"].shape[1])
            for step in range(tau_s):
                m_cur = (m_targ - 1 - tau_s + step) % 12
                G_seq = cslim["G_months"][m_cur] @ G_seq
            gE_m.append(round(float(np.linalg.norm(G_seq.T @ st["v_E"])), 3))
            gC_m.append(round(float(np.linalg.norm(G_seq.T @ st["v_C"])), 3))
        ndj_E = float(np.mean([gE_m[10], gE_m[11], gE_m[0]]))
        amj_E = float(np.mean([gE_m[3], gE_m[4], gE_m[5]]))
        ndj_C = float(np.mean([gC_m[10], gC_m[11], gC_m[0]]))
        amj_C = float(np.mean([gC_m[3], gC_m[4], gC_m[5]]))
        cslim_seasonal_opt[f"tau_{tau_s}mo"] = dict(
            E_by_target_month=dict(zip(m_names, gE_m)),
            C_by_target_month=dict(zip(m_names, gC_m)),
            E_peak_month=m_names[int(np.argmax(gE_m))],
            C_peak_month=m_names[int(np.argmax(gC_m))],
            E_NDJ_over_AMJ_gain=round(ndj_E / max(amj_E, 1e-9), 2),
            C_NDJ_over_AMJ_gain=round(ndj_C / max(amj_C, 1e-9), 2),
        )

    cslim_cv_6mo = strict_cv_3f["cslim_split_half_cv_6mo"]
    cslim_cv_6mo_rmse = strict_cv_3f["cslim_split_half_cv_6mo_rmse"]
    cslim_cv_ablation_6mo = strict_cv_3f["cslim_floquet_cv_ablation_6mo"]
    cslim_cv_ablation_6mo_details = strict_cv_3f["cslim_floquet_cv_ablation_6mo_details"]

    ensembles = run_ensembles_and_nonlinear_test(st, lim, cslim, months, n_years=10000, seed=101)

    # 7. Sensitivity check: Equatorial-only (10S-10N) vs Full Tropical Pacific (20S-20N)
    st_eq = build_joint_eof_state(sst, ssh, taux, lat, lon, months, n_eof=10, lat_lim=10.0)
    lim_eq = fit_lim(st_eq["X"], tau=1)
    m_eq = extract_eigenmodes_summary(lim_eq["evals"], lim_eq["evecs"], st_eq["v_E"], st_eq["v_C"], top_k=3)
    opt_C_eq = compute_optimal_growth(lim_eq["L"], st_eq["v_C"], tau=6.0)
    opt_E_eq = compute_optimal_growth(lim_eq["L"], st_eq["v_E"], tau=6.0)
    eq_only_sens = dict(
        mode1=m_eq[0], mode2=m_eq[1] if len(m_eq) > 1 else None,
        opt_CP_gain6=opt_C_eq["opt_gain_per_unit_x0"],
        opt_EP_gain6=opt_E_eq["opt_gain_per_unit_x0"],
        cos_CP_EP_triggers_eq10=round(float(np.dot(opt_C_eq["x0"], opt_E_eq["x0"])), 3),
    )

    # 7b. Direct 2-field [SST, SSH] (Vimont et al. 2022 state vector) vs 3-field [SST, SSH, taux] ablation
    #     with strictly leakage-free split-half CV evaluated on identical raw held-out targets
    st_2f = build_joint_eof_state(sst, ssh, taux, lat, lon, months, n_eof=n_eof_primary, lat_lim=20.0, fields=("sst", "ssh"))
    lim_2f = fit_lim(st_2f["X"], tau=1)
    m_2f = extract_eigenmodes_summary(lim_2f["evals"], lim_2f["evecs"], st_2f["v_E"], st_2f["v_C"], top_k=3)
    p_2f = partition_modal_subspaces(lim_2f["evals"], lim_2f["evecs"])
    c_iso_2f = solve_continuous_lyapunov(lim_2f["L"], -np.eye(n_eof_primary))
    ann_2f = float(np.trace(c_iso_2f)) / float(np.sum(1.0 / (-2.0 * np.real(lim_2f["evals"]))))
    optC_2f = compute_optimal_growth(lim_2f["L"], st_2f["v_C"], tau=6.0)
    optE_2f = compute_optimal_growth(lim_2f["L"], st_2f["v_E"], tau=6.0)
    strict_cv_2f = run_strict_split_half_cv(
        sst, ssh, taux, lat, lon, months,
        n_eof=n_eof_primary, lat_lim=20.0, fields=("sst", "ssh"),
        detrend=True, ridge=1e-2, leads=(6,), run_cslim=True,
    )
    two_field_ablation = dict(
        var_exp_pct=round(st_2f["var_exp_cum"] * 100.0, 2),
        modes_top3=m_2f,
        norm_P_ENSO=p_2f["norm_P_ENSO"],
        A_NN=round(ann_2f, 3),
        cos_CP_EP_triggers=round(float(np.dot(optC_2f["x0"], optE_2f["x0"])), 3),
        lim_cv_6mo={k: strict_cv_2f["split_half_cv_skill"]["lead_6mo"][k]["LIM_r"] for k in ("Nino34", "E_idx", "C_idx")},
        lim_cv_6mo_pooled={k: strict_cv_2f["split_half_cv_skill"]["lead_6mo"][k]["LIM_pooled_r"] for k in ("Nino34", "E_idx", "C_idx")},
        lim_cv_6mo_rmse={k: strict_cv_2f["split_half_cv_skill"]["lead_6mo"][k]["LIM_rmse"] for k in ("Nino34", "E_idx", "C_idx")},
        cslim_cv_6mo={k: strict_cv_2f["cslim_split_half_cv_6mo"][k] for k in ("Nino34", "E_idx", "C_idx")},
        cslim_cv_6mo_pooled={k: strict_cv_2f["cslim_floquet_cv_ablation_6mo_details"]["pooled_r"]["Full_CSLIM"][k] for k in ("Nino34", "E_idx", "C_idx")},
        cslim_cv_6mo_rmse={k: strict_cv_2f["cslim_split_half_cv_6mo_rmse"][k] for k in ("Nino34", "E_idx", "C_idx")},
    )

    return dict(
        label=label,
        years=[int(years.min()), int(years.max())],
        n_months=int(nt),
        n_eof_primary=n_eof_primary,
        var_exp_pct=round(st["var_exp_cum"] * 100.0, 2),
        neg_q_frac=round(lim["neg_q_frac"], 4),
        eigenmodes_top6=modes,
        bootstrap_mode_ci=boot_modes,
        floquet_modes_top4=floquet_modes,
        floquet_modal_nonorthogonality=floquet_nonorthogonality,
        floquet_modal_variance_decomposition=floquet_var_decomp,
        cslim_seasonal_opt_growth=cslim_seasonal_opt,
        cslim_split_half_cv_6mo=cslim_cv_6mo,
        cslim_split_half_cv_6mo_rmse=cslim_cv_6mo_rmse,
        cslim_floquet_cv_ablation_6mo=cslim_cv_ablation_6mo,
        cslim_floquet_cv_ablation_6mo_details=cslim_cv_ablation_6mo_details,
        tau_test=tau_test,
        eof_convergence=eof_conv,
        cv_protocol="strict_training_half_preprocessing_raw_targets_2fold_mean_r",
        zero_leakage_canary_check=zero_leakage_check,
        split_half_cv_skill=cv_skill,
        split_half_cv_modal_ablation=cv_modal_ablation,
        split_half_cv_nodetrend_6mo=split_half_cv_nodetrend_6mo,
        modal_nonorthogonality=modal_nonorthogonality,
        white_noise_nonnormality=white_noise_nn,
        modal_variance_decomposition=modal_var_decomp,
        optimal_nonnormal_growth=opt_growth,
        stochastic_ensembles_10kyr=ensembles,
        eq10_domain_sensitivity=eq_only_sens,
        two_field_sst_ssh_ablation=two_field_ablation,
    )


def run_pillar_b(verbose=True):
    d = np.load(os.path.join(DATA_DIR, "coupled_trop_pac_lim.npz"))
    lat = d["lat"]; lon = d["lon"]

    synth = run_synthetic_ground_truth_test()
    godas_lim = analyze_coupled_dataset(
        d["godas_sst"], d["godas_ssh"], d["godas_taux"], lat, lon,
        d["godas_years"], d["godas_months"], "GODAS Coupled [SST,SSH,taux] (1980-2025)", n_eof_primary=14
    )
    soda_lim = analyze_coupled_dataset(
        d["soda_sst"], d["soda_ssh"], d["soda_taux"], lat, lon,
        d["soda_years"], d["soda_months"], "SODA v2.2.4 Coupled [SST,SSH,taux] (1958-2008)", n_eof_primary=14
    )

    # 154-yr (1870-2023) 4-SST-product centennial non-Gaussian asymmetry benchmark
    obs_df = pd.read_csv(os.path.join(DATA_DIR, "obs_monthly_indices.csv"))
    obs_154yr_asym = {}
    for ds_nm in ("ERSSTv5", "HadISST1", "COBE2", "KaplanV2"):
        sub_o = obs_df[(obs_df["dataset"] == ds_nm) & (obs_df["year"] >= 1870) & (obs_df["year"] <= 2023)]
        n3_o = sub_o["nino3"].values.astype(float).copy()
        n4_o = sub_o["nino4"].values.astype(float).copy()
        mos_o = sub_o["month"].values
        t_o = np.arange(len(n3_o), dtype=float)
        for arr_o in (n3_o, n4_o):
            arr_o -= np.polyval(np.polyfit(t_o, arr_o, 1), t_o)
            for m_i in range(1, 13):
                arr_o[mos_o == m_i] -= np.mean(arr_o[mos_o == m_i])
        X2_o = np.column_stack([n3_o, n4_o])
        ev2, ec2 = np.linalg.eigh(np.cov(X2_o.T))
        o2 = np.argsort(ev2)[::-1]; ev2, ec2 = ev2[o2], ec2[:, o2]
        if ec2[0, 0] + ec2[1, 0] < 0:
            ec2[:, 0] *= -1
        if ec2[1, 1] - ec2[0, 1] < 0:
            ec2[:, 1] *= -1
        pc1_o = (X2_o @ ec2[:, 0]) / np.sqrt(ev2[0])
        pc2_o = (X2_o @ ec2[:, 1]) / np.sqrt(ev2[1])
        obs_154yr_asym[ds_nm] = distribution_metrics(
            (pc1_o - pc2_o) / np.sqrt(2.0), (pc1_o + pc2_o) / np.sqrt(2.0),
            n3_o, n4_o, pc1_o, pc2_o, mos_o
        )

    out = dict(
        synthetic_ground_truth=synth,
        obs_154yr_1870_2023_sst_asymmetries=obs_154yr_asym,
        godas_1980_2025=godas_lim,
        soda_1958_2008=soda_lim,
    )

    if verbose:
        print("=== PILLAR B: COUPLED LIM, MODES, NON-NORMAL GROWTH & NONLINEAR ENSEMBLES ===")
        print(f"Synthetic test cleanly_separated={synth['cleanly_separated']} | "
              f"S1 n_osc={synth['S1_single_nonnormal']['n_lightly_damped_osc_modes']} (nonnorm={synth['S1_single_nonnormal']['nonnormal_ratio']}x) | "
              f"S2 n_osc={synth['S2_two_distinct_modes']['n_lightly_damped_osc_modes']} (nonnorm={synth['S2_two_distinct_modes']['nonnormal_ratio']}x)")
        for res in (godas_lim, soda_lim):
            print(f"\n[{res['label']}] var_exp={res['var_exp_pct']}%, neg_Q={res['neg_q_frac']}")
            for i, m in enumerate(res["eigenmodes_top6"][:4], 1):
                print(f"  Mode {i}: tau_d={m['tau_damp_mo']} mo, T={m['period_mo']} mo, osc={m['oscillatory']}, C/E={m['C_over_E_ratio']}")
            print(f"  Bootstrap CIs: {res['bootstrap_mode_ci']}")
            print(f"  Floquet Mode 1: {res['floquet_modes_top4'][0]} | Mode 2: {res['floquet_modes_top4'][1]}")
            og6 = res["optimal_nonnormal_growth"]["tau_6mo"]
            print(f"  Optimal Growth (tau=6 mo): SST max_amp={og6['general_SST_max_amp']} (nonnorm ratio={og6['nonnormal_amp_ratio']}x) | "
                  f"CP offeq={og6['opt_CP_init_energy']['total_offeq']} (taux_offeq={og6['opt_CP_init_energy']['taux_offeq']}, sst_offeq={og6['opt_CP_init_energy']['sst_offeq']}, ssh_eq={og6['opt_CP_init_energy']['ssh_eq']}) | "
                  f"EP offeq={og6['opt_EP_init_energy']['total_offeq']} (ssh_eq={og6['opt_EP_init_energy']['ssh_eq']}) | cos(CP,EP)={og6['cos_sim_optCP_optEP_triggers']}")
            print(f"  Observed onset proj (6 mo lead): {og6['obs_precursor_proj']}")
            ens = res["stochastic_ensembles_10kyr"]
            for ek in ("observed", "single_mode_only_10kyr", "linear_LIM_10kyr", "cslim_linear_10kyr", "nl_cslim_multnoise_10kyr"):
                e = ens[ek]
                print(f"  Ens [{ek:24s}]: varC/E={e['var_C_over_E']:.3f}, CP_fr={e['CP_frac_EC']:.3f}, skewE={e['skew_E']:+.3f}, skewC={e['skew_C']:+.3f}, quadA={e['pc1_pc2_quad_a']:+.4f}, phLock={e['phase_lock_NDJ_AMJ']:.3f}")

    return out


if __name__ == "__main__":
    run_pillar_b(verbose=True)
