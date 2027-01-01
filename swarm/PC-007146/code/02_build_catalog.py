#!/usr/bin/env python3
"""
Build multi-definition PSP switchback catalogs and exact valid exposure quadrature tables
from 1-second cached encounter files (.tmp/pc007146/enc_1s/E*.npz).

Outputs in submission/PC-007146/data/:
  - events_L26.csv.gz        (baseline matching arXiv:2607.10516)
  - events_variants.csv.gz   (z03, z07, zb15, zb25, Br_rev, T2h, T12h)
  - exposure_30s.npz         (exact valid-exposure quadrature points w_s = valid seconds in 30s bin)
  - hourly_stats_L26.csv.gz  (1-hr bin stats for conditional vs unconditional nu_SB diagnostic)
  - encounter_summary.csv    (comparison of our L26 event counts vs Table 1 of 2607.10516)
"""
import argparse
import glob
import os
import time
import numpy as np
import pandas as pd

CODE_DIR = os.path.dirname(os.path.abspath(__file__))
SUB_DIR = os.path.abspath(os.path.join(CODE_DIR, ".."))
ROOT = os.path.abspath(os.path.join(SUB_DIR, ".."))
RSUN_KM = 695700.0
MU0 = 4e-7 * np.pi
M_H = 1.67262192369e-27
A_HE = 0.04
OMEGA_SUN = 2.8653e-6  # rad/s equatorial sidereal


def block_median_1d(arr, block_s):
    """NaN-aware block median downsampling by factor block_s."""
    n = len(arr)
    nb = n // block_s
    if nb == 0:
        return np.array([np.nan]), np.array([0.0])
    x = arr[:nb * block_s].reshape(nb, block_s)
    # Suppress empty-slice warnings via count check
    valid = np.isfinite(x).sum(axis=1)
    out = np.full(nb, np.nan, dtype=np.float64)
    has = valid > 0
    if np.any(has):
        out[has] = np.nanmedian(x[has], axis=1)
    centers = (np.arange(nb, dtype=np.float64) + 0.5) * block_s
    return out, centers


def rolling_median_interp(arr, win_s, block_s=60, min_frac=0.25):
    """Fast NaN-aware running median via block medians + pandas rolling + linear interp back to 1s."""
    bvals, bc = block_median_interp_grid(arr, block_s)
    win_b = max(3, int(round(win_s / block_s)))
    if win_b % 2 == 0:
        win_b += 1
    min_p = max(1, int(np.ceil(min_frac * win_b)))
    s = pd.Series(bvals).rolling(win_b, center=True, min_periods=min_p).median().to_numpy()
    t = np.arange(len(arr), dtype=np.float64) + 0.5
    ok = np.isfinite(s)
    if np.sum(ok) < 2:
        return np.full(len(arr), np.nan, dtype=np.float64)
    return np.interp(t, bc[ok], s[ok], left=s[ok][0], right=s[ok][-1])


def block_median_interp_grid(arr, block_s):
    return block_median_1d(arr, block_s)


def compute_b0_iterated(B, win_s=6 * 3600, z_bound=0.05, n_iter=3, max_bridge_s=12 * 3600):
    """
    Iterated running-median background magnetic field B0 matching Li, Shi & Ding (2026) Sec. II.2:
    initial T0 running median, then iteratively mask deflected points (z >= z_bound) and recompute
    the T0 running median across remaining quiet-wind intervals (interpolating across short gaps).
    """
    B0 = np.column_stack([rolling_median_interp(B[:, j], win_s, block_s=60, min_frac=0.2) for j in range(3)])
    B_norm = np.linalg.norm(B, axis=1)

    for _ in range(n_iter):
        B0_norm = np.linalg.norm(B0, axis=1)
        dot = np.sum(B * B0, axis=1)
        cos_t = np.clip(dot / np.maximum(B_norm * B0_norm, 1e-12), -1.0, 1.0)
        z = 0.5 * (1.0 - cos_t)
        B_masked = np.where((np.isfinite(z) & (z < z_bound))[:, None], B, np.nan)
        B0_new = np.column_stack([rolling_median_interp(B_masked[:, j], win_s, block_s=60, min_frac=0.05) for j in range(3)])
        ok = np.isfinite(B0_new[:, 0])
        B0[ok] = B0_new[ok]

    B0_norm = np.linalg.norm(B0, axis=1)
    cos_t = np.clip(np.sum(B * B0, axis=1) / np.maximum(B_norm * B0_norm, 1e-12), -1.0, 1.0)
    z = 0.5 * (1.0 - cos_t)
    return B0, z


def bg_1hr_median(arr, bg_mask, win_s=3600, block_s=30):
    """Median of arr restricted to bg_mask in a centered +/- win_s/2 window."""
    masked = np.where(bg_mask, arr, np.nan)
    bvals, bc = block_median_1d(masked, block_s)
    win_b = max(3, int(round(win_s / block_s)))
    if win_b % 2 == 0:
        win_b += 1
    s = pd.Series(bvals).rolling(win_b, center=True, min_periods=1).median().to_numpy()
    t = np.arange(len(arr), dtype=np.float64) + 0.5
    ok = np.isfinite(s)
    if np.sum(ok) < 2:
        return np.full(len(arr), np.nan, dtype=np.float64)
    out = np.interp(t, bc[ok], s[ok], left=np.nan, right=np.nan)
    # Mask wide gaps > 6 hr
    idx = np.searchsorted(bc[ok], t)
    inside = (idx > 0) & (idx < np.sum(ok))
    gap = np.full(len(arr), np.inf)
    ok_t = bc[ok]
    gap[inside] = ok_t[idx[inside]] - ok_t[idx[inside] - 1]
    out[gap > 6 * 3600] = np.nan
    return out


def compute_rolling_helicity(B, B0, V, np0, win_s=3600, step_s=60):
    """
    Compute rolling outward-rectified normalized cross helicity sigma_c_out and residual energy sigma_r
    at step_s resolution, interpolated to 1s.
    Sign convention: outward-propagating Alfven waves have dv = -sign(B_R0) * db, so
    sigma_c_out = -sign(B_R0) * 2 <dv.db> / (<|dv|^2> + <|db|^2>) ~ +1.
    """
    n = len(B)
    nb = n // step_s
    # Block means for B, B0, V, np0
    def bmean(x):
        m = x[:nb * step_s].reshape(nb, step_s)
        cnt = np.isfinite(m).sum(axis=1)
        sm = np.nansum(m, axis=1)
        return np.where(cnt > 0, sm / np.maximum(cnt, 1), np.nan)

    Bm = np.column_stack([bmean(B[:, j]) for j in range(3)])
    B0m = np.column_stack([bmean(B0[:, j]) for j in range(3)])
    Vm = np.column_stack([bmean(V[:, j]) for j in range(3)])
    nm = bmean(np0)
    # Convert B (nT) to Alfven units (km/s): b_A = B_nT*1e-9 / sqrt(mu0*(1+4A_He)*n_cm-3*1e6*m_H) * 1e-3
    rho = (1.0 + 4.0 * A_HE) * nm * 1e6 * M_H
    fac = 1e-12 / np.sqrt(MU0 * np.maximum(rho, 1e-30))  # nT -> km/s
    fac = np.where(np.isfinite(nm) & (nm > 0), fac, np.nan)

    # Fluctuations relative to local rolling win_s mean
    w = max(5, int(round(win_s / step_s)))
    dB = np.empty_like(Bm)
    dV = np.empty_like(Vm)
    for j in range(3):
        dB[:, j] = Bm[:, j] - pd.Series(Bm[:, j]).rolling(w, center=True, min_periods=w // 4).mean().to_numpy()
        dV[:, j] = Vm[:, j] - pd.Series(Vm[:, j]).rolling(w, center=True, min_periods=w // 4).mean().to_numpy()
    db = dB * fac[:, None]

    vb = np.sum(dV * db, axis=1)
    v2 = np.sum(dV * dV, axis=1)
    b2 = np.sum(db * db, axis=1)
    # Only where both dV and db are finite
    ok = np.isfinite(vb) & np.isfinite(v2) & np.isfinite(b2)
    vb_s = pd.Series(np.where(ok, vb, np.nan)).rolling(w, center=True, min_periods=w // 4).mean().to_numpy()
    v2_s = pd.Series(np.where(ok, v2, np.nan)).rolling(w, center=True, min_periods=w // 4).mean().to_numpy()
    b2_s = pd.Series(np.where(ok, b2, np.nan)).rolling(w, center=True, min_periods=w // 4).mean().to_numpy()
    denom = v2_s + b2_s
    br_sign = np.where(B0m[:, 0] >= 0, 1.0, -1.0)
    sc_out = np.where(denom > 1e-6, -br_sign * 2.0 * vb_s / np.maximum(denom, 1e-6), np.nan)
    sr = np.where(denom > 1e-6, (v2_s - b2_s) / np.maximum(denom, 1e-6), np.nan)

    centers = (np.arange(nb, dtype=np.float64) + 0.5) * step_s
    t = np.arange(n, dtype=np.float64) + 0.5
    ok_sc = np.isfinite(sc_out)
    ok_sr = np.isfinite(sr)
    sc_1s = np.interp(t, centers[ok_sc], sc_out[ok_sc], left=np.nan, right=np.nan) if np.sum(ok_sc) >= 2 else np.full(n, np.nan)
    sr_1s = np.interp(t, centers[ok_sr], sr[ok_sr], left=np.nan, right=np.nan) if np.sum(ok_sr) >= 2 else np.full(n, np.nan)
    return sc_1s, sr_1s


def find_events(z, B, B0, pad_sig, core_mask, z_sb=0.5, z_bound=0.05, br_rev=False,
                db_thresh=0.15, pad_frac_thresh=0.80, pad_buf_s=300, max_nan_s=5):
    """
    Identify switchback intervals [i0, i1) (inclusive-exclusive) inside core_mask.
    For br_rev=True, uses B_R * B_R0 < 0 as the trigger and z >= z_bound as boundary (or sign flip).
    """
    n = len(z)
    Bmag = np.linalg.norm(B, axis=1)
    good_b = np.isfinite(Bmag) & np.isfinite(z)

    if br_rev:
        # Direct radial polarity reversal relative to B_R0
        trig = good_b & core_mask & (B[:, 0] * B0[:, 0] < 0)
        # Bound region is contiguous polarity reversal
        in_bnd = good_b & (B[:, 0] * B0[:, 0] < 0)
    else:
        trig = good_b & core_mask & (z > z_sb)
        in_bnd = good_b & (z >= z_bound)

    if not np.any(trig):
        return []

    # Find contiguous runs of in_bnd (bridge tiny NaN gaps <= max_nan_s? Actually allow if z finite or NaN <=2s)
    # Build padded boolean mask bridging NaNs of length <= 2s inside in_bnd
    nan_b = ~good_b
    bnd = in_bnd.copy()
    if max_nan_s > 0:
        # Fill isolated NaNs of length 1..max_nan_s flanked by True
        i_false = np.flatnonzero(~bnd)
        # Fast contiguous run finder on bnd
    edges = np.diff(np.concatenate([[0], bnd.astype(np.int8), [0]]))
    starts = np.flatnonzero(edges == 1)
    ends = np.flatnonzero(edges == -1)

    # Precompute PAD polarity: +1 if >0.2, -1 if <-0.2, 0 otherwise, NaN=-99
    pad_pol = np.full(n, -99, dtype=np.int8)
    valid_p = np.isfinite(pad_sig)
    pad_pol[valid_p & (pad_sig > 0.2)] = 1
    pad_pol[valid_p & (pad_sig < -0.2)] = -1
    pad_pol[valid_p & (np.abs(pad_sig) <= 0.2)] = 0

    events = []
    # Check which runs contain a trigger inside core_mask
    trig_idx = np.flatnonzero(trig)
    run_id = np.searchsorted(starts, trig_idx, side="right") - 1
    uniq_runs = np.unique(run_id)
    for rid in uniq_runs:
        if rid < 0:
            continue
        i0 = int(starts[rid])
        i1 = int(ends[rid])
        if i1 <= i0:
            continue
        # Ensure trigger is genuinely inside this run (and midpoint in core)
        if not np.any(trig[i0:i1]):
            continue
        imid = (i0 + i1) // 2
        if not core_mask[imid]:
            continue
        # Require |B| constancy: std(|B|) / mean(|B|) < db_thresh
        bm = Bmag[i0:i1]
        bm_mean = float(np.nanmean(bm))
        bm_std = float(np.nanstd(bm))
        db_rel = bm_std / max(bm_mean, 1e-12)
        if db_rel >= db_thresh:
            continue
        # Require stable strahl electron PAD polarity (>80% same dominant nonzero polarity in [i0-5m, i1+5m])
        p0 = max(0, i0 - pad_buf_s)
        p1 = min(n, i1 + pad_buf_s)
        pp = pad_pol[p0:p1]
        pp_valid = pp[pp != -99]
        if len(pp_valid) > 0:
            n_pos = int(np.sum(pp_valid == 1))
            n_neg = int(np.sum(pp_valid == -1))
            pad_frac = max(n_pos, n_neg) / len(pp_valid)
            pad_dom = 1 if n_pos >= n_neg else -1
            pad_avail = 1
        else:
            pad_frac = np.nan
            pad_dom = 0
            pad_avail = 0
        # Enforce PAD criterion matching 2607.10516 (exclude events without valid PAD or <80%)
        if pad_avail == 0 or pad_frac <= pad_frac_thresh:
            continue
        z_seg = z[i0:i1]
        z_max = float(np.nanmax(z_seg))
        # FWHM duration in z (contiguous width >= 0.5 * z_max containing peak)
        ipk = int(np.nanargmax(z_seg))
        half = 0.5 * z_max
        lo = ipk
        while lo > 0 and z_seg[lo - 1] >= half:
            lo -= 1
        hi = ipk
        while hi + 1 < len(z_seg) and z_seg[hi + 1] >= half:
            hi += 1
        tau_fwhm = int(hi - lo + 1)
        events.append((i0, i1, db_rel, pad_frac, pad_dom, z_max, tau_fwhm))
    return events


def angle_deg(u, v):
    un = np.linalg.norm(u, axis=-1)
    vn = np.linalg.norm(v, axis=-1)
    dot = np.sum(u * v, axis=-1)
    c = np.clip(np.abs(dot) / np.maximum(un * vn, 1e-12), 0.0, 1.0)
    return np.degrees(np.arccos(c))


def process_encounter(path, def_specs, exposures_acc, events_L26_all, events_var_all, hourly_all, summary_rows):
    d = np.load(path)
    enc = int(d["enc"])
    t0 = float(d["t0"])
    t_s = float(d["t_start_core"])
    t_e = float(d["t_end_core"])
    paper_cnt = int(d["paper_sb_count"])
    B = d["B"].astype(np.float64)
    mag_qf = d["mag_qf"].astype(np.float64)
    ne_qtn = d["ne_qtn"].astype(np.float64)
    n_spi = d["n_spi"].astype(np.float64)
    V_spi = d["V_spi"].astype(np.float64)
    T_spi = d["T_spi"].astype(np.float64)
    n_spc = d["n_spc"].astype(np.float64)
    V_spc = d["V_spc"].astype(np.float64)
    R_km = d["R_km"].astype(np.float64)
    V_sc = d["V_sc"].astype(np.float64)
    pad_sig = d["pad_sig"].astype(np.float64)

    n = len(B)
    t_grid = t0 + np.arange(n, dtype=np.float64) + 0.5
    core = (t_grid >= t_s) & (t_grid <= t_e)

    # Quality mask for B: ignore major calibration flags (keep qf==0 or NaN-free)
    B_clean = B.copy()
    bad_q = np.isfinite(mag_qf) & (mag_qf != 0)
    # Only mask flag bits that indicate bad science? Actually test fraction first: if <5% bad, mask cleanly
    if np.mean(bad_q[core]) < 0.05:
        B_clean[bad_q] = np.nan

    # Primary velocity: SPAN-i (fallback to SPC for E01-E05 where SPAN-i missing)
    V_sw = V_spi.copy()
    src_spc = np.zeros(n, dtype=bool)
    if enc <= 5:
        miss = ~np.isfinite(V_sw[:, 0]) & np.isfinite(V_spc[:, 0])
        V_sw[miss] = V_spc[miss]
        src_spc[miss] = True
    # Also construct V_sw with V_T = 0 (matching 2607.10516) and full V_T
    V_sw_noVT = V_sw.copy()
    V_sw_noVT[:, 1] = 0.0
    # SPC-only V_T cross-check where available (E01-E05)
    V_sw_spcVT = V_sw.copy()
    has_spc_vt = np.isfinite(V_spc[:, 1])
    V_sw_spcVT[has_spc_vt, 1] = V_spc[has_spc_vt, 1]

    # Cache B0 & z per (win_s, z_bound) — note zb=0.50 uses same background mask as L26 (z<0.05)
    b0_cache = {}
    for w_hr, zb in [(6, 0.05), (6, 0.15), (6, 0.25), (2, 0.05), (12, 0.05)]:
        b0_cache[(w_hr, zb)] = compute_b0_iterated(B_clean, win_s=w_hr * 3600, z_bound=zb, n_iter=3)
    b0_cache[(6, 0.50)] = b0_cache[(6, 0.05)]

    # Baseline (6h, 0.05) background plasma properties
    B0, z6 = b0_cache[(6, 0.05)]
    bg = np.isfinite(z6) & (z6 < 0.05) & np.isfinite(B_clean[:, 0])

    # Background densities: prefer QTN, record has_qtn separately (like 2607.10516 4450/4982!)
    ne0_qtn = bg_1hr_median(ne_qtn, bg)
    np0_qtn = ne0_qtn / (1.0 + 2.0 * A_HE)
    n_p_part = np.where(np.isfinite(n_spi), n_spi, n_spc)
    np0_part = bg_1hr_median(n_p_part, bg)
    # Use QTN wherever available; fallback only tagged with has_qtn=0
    has_qtn = np.isfinite(np0_qtn) & (np0_qtn > 0)
    np0 = np.where(has_qtn, np0_qtn, np0_part)

    V0_noVT = np.column_stack([bg_1hr_median(V_sw_noVT[:, j], bg) for j in range(3)])
    V0_full = np.column_stack([bg_1hr_median(V_sw[:, j], bg) for j in range(3)])
    V0_spcVT = np.column_stack([bg_1hr_median(V_sw_spcVT[:, j], bg) for j in range(3)])
    T0_eV = bg_1hr_median(T_spi, bg)

    # Compute outward-propagating Alfven velocity V_A_vec (km/s)
    rho0 = (1.0 + 4.0 * A_HE) * np0 * 1e6 * M_H
    br_sign = np.where(B0[:, 0] >= 0, 1.0, -1.0)
    va_fac = 1e-12 / np.sqrt(MU0 * np.maximum(rho0, 1e-30))
    va_fac = np.where(np.isfinite(np0) & (np0 > 0), va_fac, np.nan)
    VA_vec = (br_sign * va_fac)[:, None] * B0
    VA_mag = np.linalg.norm(VA_vec, axis=1)
    MA = V0_noVT[:, 0] / np.maximum(VA_mag, 1e-6)
    MA = np.where(np.isfinite(VA_mag) & (VA_mag > 0) & np.isfinite(V0_noVT[:, 0]), MA, np.nan)

    # Rolling 1-hr outward cross helicity & residual energy
    sc_out, sr = compute_rolling_helicity(B_clean, B0, V_sw_noVT, np0, win_s=3600, step_s=60)
    sc_clip = np.clip(np.where(np.isfinite(sc_out), sc_out, 1.0), -1.0, 1.0)

    # Crossing velocities (switchback frame: V_cross = V_PSP - V_SW - alpha * V_A)
    vc1 = V_sc - V_sw_noVT - VA_vec           # alpha = 1, V_T = 0 (2607.10516 exact)
    vc0 = V_sc - V_sw_noVT                    # alpha = 0, V_T = 0 (advected/frozen-in)
    vc05 = V_sc - V_sw_noVT - 0.5 * VA_vec    # alpha = 0.5, V_T = 0
    vcsc = V_sc - V_sw_noVT - sc_clip[:, None] * VA_vec  # alpha = sigma_c_out
    vc1_full = V_sc - V0_full - VA_vec        # wait: use instantaneous or background V_sw?
    # Note 2607.10516 Sec III defines V_SW = V_0 (background median outside SBs)! Use V0 for ALL frames for exactness!
    vc1 = V_sc - V0_noVT - VA_vec
    vc0 = V_sc - V0_noVT
    vc05 = V_sc - V0_noVT - 0.5 * VA_vec
    vcsc = V_sc - V0_noVT - sc_clip[:, None] * VA_vec
    vc1_full = V_sc - V0_full - VA_vec
    vc1_spc = V_sc - V0_spcVT - VA_vec

    # Alignment axes
    rhat = np.zeros_like(B0)
    rhat[:, 0] = 1.0
    tan_psi = OMEGA_SUN * R_km / np.maximum(V0_noVT[:, 0], 50.0)
    psi = np.arctan(tan_psi)
    # Parker spiral bends toward -T for outward B_R0>0, +T for inward B_R0<0
    ps_hat = np.column_stack([br_sign * np.cos(psi), -br_sign * np.sin(psi), np.zeros(n)])

    # Crossing angles (unsigned deg)
    th_b0_vc1 = angle_deg(vc1, B0)
    th_b0_vc0 = angle_deg(vc0, B0)
    th_b0_vc05 = angle_deg(vc05, B0)
    th_b0_vcsc = angle_deg(vcsc, B0)
    th_b0_vc1_full = angle_deg(vc1_full, B0)
    th_b0_vc1_spc = angle_deg(vc1_spc, B0)
    th_rad_vc1 = angle_deg(vc1, rhat)
    th_ps_vc1 = angle_deg(vc1, ps_hat)

    sp_vc1 = np.linalg.norm(vc1, axis=1)
    sp_vc0 = np.linalg.norm(vc0, axis=1)
    sp_vc05 = np.linalg.norm(vc05, axis=1)
    sp_vcsc = np.linalg.norm(vcsc, axis=1)
    sp_vc1_full = np.linalg.norm(vc1_full, axis=1)
    sp_vc1_spc = np.linalg.norm(vc1_spc, axis=1)

    r_rsun = R_km / RSUN_KM
    valid_base = core & np.isfinite(B_clean[:, 0]) & np.isfinite(sp_vc1) & np.isfinite(MA) & has_qtn & (r_rsun >= 9.0) & (r_rsun <= 60.0)
    valid_pad = valid_base & np.isfinite(pad_sig)

    # Run all definitions
    l26_count = 0
    l26_qtn_count = 0
    l26_events_idx = []
    for name, w_hr, z_sb, zb, br_rev in def_specs:
        B0_d, z_d = b0_cache[(w_hr, zb)]
        evs = find_events(z_d, B_clean, B0_d, pad_sig, core, z_sb=z_sb, z_bound=zb, br_rev=br_rev)
        if name == "L26":
            l26_count = len(evs)
            l26_events_idx = evs
        for (i0, i1, db_rel, pad_frac, pad_dom, z_max, tau_fwhm) in evs:
            tau_s = i1 - i0
            imid = (i0 + i1) // 2
            hq = int(has_qtn[imid])
            if name == "L26" and hq:
                l26_qtn_count += 1
            # Use exact integral sum(sp * 1s) over [i0, i1) (filling internal NaNs with median)
            def integrate(sp_arr):
                seg = sp_arr[i0:i1]
                ok = np.isfinite(seg)
                if not np.any(ok):
                    return np.nan
                return float(np.nanmean(seg) * tau_s)

            # Event-level B0_d/z_d crossing metrics use baseline B0 for frame consistency
            row = {
                "def": name,
                "enc": enc,
                "t_start": t_grid[i0],
                "t_end": t_grid[i1 - 1],
                "tau_s": tau_s,
                "tau_fwhm_s": tau_fwhm,
                "r_Rsun": float(np.nanmedian(r_rsun[i0:i1])),
                "has_qtn": hq,
                "MA": float(np.nanmedian(MA[i0:i1])),
                "VR": float(np.nanmedian(V0_noVT[i0:i1, 0])),
                "VT_spi": float(np.nanmedian(V0_full[i0:i1, 1])),
                "VT_spc": float(np.nanmedian(V0_spcVT[i0:i1, 1])) if np.any(has_spc_vt[i0:i1]) else np.nan,
                "VA_mag": float(np.nanmedian(VA_mag[i0:i1])),
                "B0_mag": float(np.nanmedian(np.linalg.norm(B0[i0:i1], axis=1))),
                "ne_qtn": float(np.nanmedian(ne_qtn[i0:i1])) if (hq and np.any(np.isfinite(ne_qtn[i0:i1]))) else np.nan,
                "T_eV": float(np.nanmedian(T0_eV[i0:i1])),
                "sc_out": float(np.nanmedian(sc_out[i0:i1])),
                "sr": float(np.nanmedian(sr[i0:i1])),
                "z_max": z_max,
                "db_rel": db_rel,
                "pad_frac": pad_frac,
                "pad_dom": pad_dom,
                "D_vc1": integrate(sp_vc1),
                "D_vc0": integrate(sp_vc0),
                "D_vc05": integrate(sp_vc05),
                "D_vcsc": integrate(sp_vcsc),
                "D_vc1_fullVT": integrate(sp_vc1_full),
                "D_vc1_spcVT": integrate(sp_vc1_spc) if np.any(has_spc_vt[i0:i1]) else np.nan,
                "vc1_mag": float(np.nanmean(sp_vc1[i0:i1])),
                "vc0_mag": float(np.nanmean(sp_vc0[i0:i1])),
                "vc05_mag": float(np.nanmean(sp_vc05[i0:i1])),
                "vcsc_mag": float(np.nanmean(sp_vcsc[i0:i1])),
                "vc1_fullVT_mag": float(np.nanmean(sp_vc1_full[i0:i1])),
                "vc1_spcVT_mag": float(np.nanmean(sp_vc1_spc[i0:i1])) if np.any(has_spc_vt[i0:i1]) else np.nan,
                "th_b0_vc1": float(np.nanmedian(th_b0_vc1[i0:i1])),
                "th_b0_vc0": float(np.nanmedian(th_b0_vc0[i0:i1])),
                "th_b0_vc05": float(np.nanmedian(th_b0_vc05[i0:i1])),
                "th_b0_vcsc": float(np.nanmedian(th_b0_vcsc[i0:i1])),
                "th_b0_vc1_fullVT": float(np.nanmedian(th_b0_vc1_full[i0:i1])),
                "th_b0_vc1_spcVT": float(np.nanmedian(th_b0_vc1_spc[i0:i1])) if np.any(has_spc_vt[i0:i1]) else np.nan,
                "th_rad_vc1": float(np.nanmedian(th_rad_vc1[i0:i1])),
                "th_ps_vc1": float(np.nanmedian(th_ps_vc1[i0:i1])),
                "hr_idx": int((t_grid[imid] - t_s) // 3600),
            }
            if name == "L26":
                events_L26_all.append(row)
            else:
                events_var_all.append(row)

    # Hourly stats for reproducing 2607.10516 Eq. (4) conditional vs unconditional nu_SB & P_SB
    in_sb_mask = np.zeros(n, dtype=bool)
    for (i0, i1, *_rest) in l26_events_idx:
        if has_qtn[(i0 + i1) // 2]:
            in_sb_mask[i0:i1] = True
    n_hr = int(np.ceil((t_e - t_s) / 3600.0))
    ev_by_hr = {}
    for (i0, i1, *_rest) in l26_events_idx:
        imid = (i0 + i1) // 2
        if has_qtn[imid]:
            hi = int((t_grid[imid] - t_s) // 3600)
            ev_by_hr.setdefault(hi, []).append((i0, i1))

    for hi in range(n_hr):
        hs = t_s + hi * 3600.0
        he = min(t_e, hs + 3600.0)
        m = (t_grid >= hs) & (t_grid < he) & valid_pad
        w_sec = int(np.sum(m))
        if w_sec < 600:  # require >=10 valid min in hour
            continue
        ds_km = float(np.sum(sp_vc1[m]))
        ds0_km = float(np.sum(sp_vc0[m]))
        nev = len(ev_by_hr.get(hi, []))
        sb_sec = int(np.sum(m & in_sb_mask))
        ds_sb_km = float(np.sum(sp_vc1[m & in_sb_mask]))
        # Path length outside SBs (diagnostic comparison; 2607.10516 Sec. III divides by full hourly path ds_km -> nu_per_1e6km_tot)
        ds_amb_km = max(ds_km - ds_sb_km, 1.0)
        hourly_all.append({
            "enc": enc,
            "hr_idx": hi,
            "valid_s": w_sec,
            "n_sb": nev,
            "ds_km": ds_km,
            "ds0_km": ds0_km,
            "ds_sb_km": ds_sb_km,
            "ds_amb_km": ds_amb_km,
            "sb_frac_t": sb_sec / w_sec,
            "sb_frac_s": ds_sb_km / max(ds_km, 1.0),
            "nu_per_1e6km_tot": nev / max(ds_km / 1e6, 1e-6),
            "nu_per_1e6km_amb": nev / max(ds_amb_km / 1e6, 1e-6),
            "r_Rsun": float(np.nanmedian(r_rsun[m])),
            "MA": float(np.nanmedian(MA[m])),
            "VR": float(np.nanmedian(V0_noVT[m, 0])),
            "th_b0_vc1": float(np.nanmedian(th_b0_vc1[m])),
            "th_b0_vc0": float(np.nanmedian(th_b0_vc0[m])),
            "th_rad_vc1": float(np.nanmedian(th_rad_vc1[m])),
            "th_ps_vc1": float(np.nanmedian(th_ps_vc1[m])),
            "sc_out": float(np.nanmedian(sc_out[m])),
            "vc1_mag": float(np.nanmedian(sp_vc1[m])),
        })

    # Exact 30-s exposure quadrature table (every valid 30s bin weighted by exact valid seconds w_s!)
    bs = 30
    nb = n // bs
    vp_b = valid_pad[:nb * bs].reshape(nb, bs)
    w_b = vp_b.sum(axis=1)
    keep = w_b > 0
    if np.any(keep):
        def bavg(a):
            x = np.where(vp_b[keep], a[:nb * bs].reshape(nb, bs)[keep], np.nan)
            return np.nanmean(x, axis=1).astype(np.float32)

        exposures_acc["enc"].append(np.full(np.sum(keep), enc, dtype=np.int16))
        exposures_acc["w_s"].append(w_b[keep].astype(np.float32))
        exposures_acc["r_Rsun"].append(bavg(r_rsun))
        exposures_acc["MA"].append(bavg(MA))
        exposures_acc["VR"].append(bavg(V0_noVT[:, 0]))
        exposures_acc["VA_mag"].append(bavg(VA_mag))
        exposures_acc["sc_out"].append(bavg(sc_out))
        exposures_acc["sp_vc1"].append(bavg(sp_vc1))
        exposures_acc["sp_vc0"].append(bavg(sp_vc0))
        exposures_acc["sp_vc05"].append(bavg(sp_vc05))
        exposures_acc["sp_vcsc"].append(bavg(sp_vcsc))
        exposures_acc["sp_vc1_full"].append(bavg(sp_vc1_full))
        exposures_acc["th_b0_vc1"].append(bavg(th_b0_vc1))
        exposures_acc["th_b0_vc0"].append(bavg(th_b0_vc0))
        exposures_acc["th_b0_vc05"].append(bavg(th_b0_vc05))
        exposures_acc["th_b0_vcsc"].append(bavg(th_b0_vcsc))
        exposures_acc["th_b0_vc1_full"].append(bavg(th_b0_vc1_full))
        exposures_acc["th_rad_vc1"].append(bavg(th_rad_vc1))
        exposures_acc["th_ps_vc1"].append(bavg(th_ps_vc1))
        exposures_acc["in_sb_s"].append((vp_b[keep] & in_sb_mask[:nb * bs].reshape(nb, bs)[keep]).sum(axis=1).astype(np.float32))
        # Also track raw valid_base (including no-PAD exposure just for diagnostic)
        n_qtn_s = float(np.sum(valid_pad))

    summary_rows.append({
        "enc": enc,
        "paper_sb_count": paper_cnt,
        "our_L26_total": l26_count,
        "our_L26_qtn": l26_qtn_count,
        "valid_pad_hr": float(np.sum(valid_pad) / 3600.0),
        "valid_base_hr": float(np.sum(valid_base) / 3600.0),
        "r_min": float(np.nanmin(r_rsun[core])),
        "r_max": float(np.nanmax(r_rsun[core])),
        "med_MA": float(np.nanmedian(MA[valid_pad])) if np.any(valid_pad) else np.nan,
        "med_sc_out": float(np.nanmedian(sc_out[valid_pad])) if np.any(valid_pad) else np.nan,
        "med_th_vc1": float(np.nanmedian(th_b0_vc1[valid_pad])) if np.any(valid_pad) else np.nan,
    })
    print(f"E{enc:02d}: paper={paper_cnt:3d}  ours_L26={l26_count:3d}  ours_qtn={l26_qtn_count:3d}  "
          f"valid_hr={np.sum(valid_pad)/3600.0:5.1f}  med_MA={summary_rows[-1]['med_MA']:4.2f}  "
          f"med_sc={summary_rows[-1]['med_sc_out']:+4.2f}  med_th={summary_rows[-1]['med_th_vc1']:4.1f}deg", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--indir", type=str, default=os.path.join(ROOT, ".tmp/pc007146/enc_1s"))
    ap.add_argument("--outdir", type=str, default=os.path.join(SUB_DIR, "data"))
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    # (name, T0_hr, z_sb, z_bound, br_rev)
    def_specs = [
        ("L26",      6, 0.5, 0.05, False),
        ("z03",      6, 0.3, 0.05, False),
        ("z07",      6, 0.7, 0.05, False),
        ("zb15",     6, 0.5, 0.15, False),
        ("zb25",     6, 0.5, 0.25, False),
        ("z05_core", 6, 0.5, 0.50, False),
        ("Br_rev",   6, 0.5, 0.05, True),
        ("T2h",      2, 0.5, 0.05, False),
        ("T12h",    12, 0.5, 0.05, False),
    ]

    files = sorted(glob.glob(os.path.join(args.indir, "E*.npz")))
    print(f"Processing {len(files)} encounter files...", flush=True)
    t0 = time.time()

    keys = ["enc", "w_s", "r_Rsun", "MA", "VR", "VA_mag", "sc_out",
            "sp_vc1", "sp_vc0", "sp_vc05", "sp_vcsc", "sp_vc1_full",
            "th_b0_vc1", "th_b0_vc0", "th_b0_vc05", "th_b0_vcsc", "th_b0_vc1_full",
            "th_rad_vc1", "th_ps_vc1", "in_sb_s"]
    exp_acc = {k: [] for k in keys}
    ev_L26, ev_var, hr_all, summ = [], [], [], []

    for f in files:
        process_encounter(f, def_specs, exp_acc, ev_L26, ev_var, hr_all, summ)

    df_l26 = pd.DataFrame(ev_L26)
    df_var = pd.DataFrame(ev_var)
    df_hr = pd.DataFrame(hr_all)
    df_sum = pd.DataFrame(summ)

    df_l26.to_csv(os.path.join(args.outdir, "events_L26.csv.gz"), index=False)
    df_var.to_csv(os.path.join(args.outdir, "events_variants.csv.gz"), index=False)
    df_hr.to_csv(os.path.join(args.outdir, "hourly_stats_L26.csv.gz"), index=False)
    df_sum.to_csv(os.path.join(args.outdir, "encounter_summary.csv"), index=False)
    exp_out = {k: np.concatenate(v) for k, v in exp_acc.items() if v}
    np.savez_compressed(os.path.join(args.outdir, "exposure_30s.npz"), **exp_out)

    print(f"\nDone in {time.time()-t0:.1f}s!")
    print(f"Total paper={df_sum['paper_sb_count'].sum()}  ours_L26={df_sum['our_L26_total'].sum()}  "
          f"ours_qtn={df_sum['our_L26_qtn'].sum()}  valid_hr={df_sum['valid_pad_hr'].sum():.1f}")
    print("Variant counts:\n", df_var["def"].value_counts().to_string())


if __name__ == "__main__":
    main()
