#!/usr/bin/env python3
"""
Ballistic backmapping + 36-member exact spectral PFSS uncertainty ensemble
for Solar Orbiter (2022-2023) and ACE 1 AU (2022-2023) catalogues:
  - R_ss in {1.5, 2.0, 2.5, 3.0} R_sun
  - l_max in {30, 60, 90}
  - v_bal in {0.9, 1.0, 1.1} * v_R
  - Plus magnetogram epoch shift (+-2 days) at nominal (R_ss=2.5, l_max=60)
  - Plus local 4-point squashing/separatrix proxy Q and HCS angular distance
  - Plus photospheric polar-cap connectivity verification (connected to |lat|>=65 deg)
  - Plus empirical sign test of ballistic longitude shift (+Omega*dt vs -Omega*dt vs 0)
"""
import datetime
import json
import os
import sys
import time
import numpy as np
import pandas as pd
from scipy.ndimage import label as cc_label

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pfss_spectral import SpectralPFSS

TMP_DIR = os.path.abspath(".tmp/PC-004221")
GONG_DIR = os.path.join(TMP_DIR, "gong_mrzqs")
SUB_DIR = os.path.abspath("submission/PC-004221")

OMEGA_CARR_DEG_S = 360.0 / (25.38 * 86400.0)  # 0.000164171 deg/s sidereal
AU_KM = 1.495978707e8
RSUN_KM = 6.957e5

RSS_GRID = [1.5, 2.0, 2.5, 3.0]
LMAX_GRID = [30, 60, 90]
VBAL_GRID = [0.9, 1.0, 1.1]


def list_gong_maps():
    """Return sorted list of (unix_day_mid, date_str, path) for all cached GONG maps."""
    maps = []
    for fn in sorted(os.listdir(GONG_DIR)):
        if fn.startswith("mrzqs_") and fn.endswith(".fits.gz"):
            d8 = fn[6:14]
            dt = datetime.datetime.strptime(d8, "%Y%m%d").replace(tzinfo=datetime.timezone.utc)
            # Maps were chosen closest to 12:00 UT
            maps.append((dt.timestamp() + 43200.0, d8, os.path.join(GONG_DIR, fn)))
    return maps


def match_nearest_gong(t_launch_arr, gong_maps):
    g_ts = np.array([m[0] for m in gong_maps], dtype=np.float64)
    idx = np.searchsorted(g_ts, t_launch_arr)
    idx = np.clip(idx, 0, len(g_ts) - 1)
    # Check idx-1 if closer
    prev = np.maximum(idx - 1, 0)
    use_prev = np.abs(t_launch_arr - g_ts[prev]) < np.abs(t_launch_arr - g_ts[idx])
    return np.where(use_prev, prev, idx)


def ballistic_ss_lon(sc_lon_deg, r_au, vr_kms, rss_rsun, sign=+1.0):
    """Ballistic Parker-spiral projection from (r_au, sc_lon_deg) to source surface R_ss.
    Exact inertial derivation: phi_ss = (phi_sc + Omega_sidereal * dt) mod 360.
    """
    dist_km = np.maximum(r_au * AU_KM - rss_rsun * RSUN_KM, 0.0)
    dt_s = dist_km / np.maximum(vr_kms, 150.0)
    lon_ss = np.mod(sc_lon_deg + sign * OMEGA_CARR_DEG_S * dt_s, 360.0)
    return lon_ss, dt_s


def classify_topology_member(abs_lat0, abs_b0_raw, theta_hcs, ar_b0_cut=30.0, polar_lat_cut=45.0, hcs_cut=8.0):
    """Assign 4-class coronal topology code per ensemble member:
       0 = AR_highB0     (|lat0| <= 45 deg and |B0_raw| >= 30 G)
       1 = Polar_CH      (|lat0| >  45 deg and |B0_raw| <  30 G)
       2 = LowLat_CH     (|lat0| <= 45 deg and |B0_raw| <  30 G and theta_hcs >= 8 deg)
       3 = Streamer_HCS  (|lat0| <= 45 deg and |B0_raw| <  30 G and theta_hcs <  8 deg)
    Note: rare high-lat & high-B0 points (>45 deg, >=30 G) are assigned AR_highB0 if lat<=55 else Polar_CH.
    """
    code = np.full(len(abs_lat0), 2, dtype=np.int8)
    is_ar = (abs_b0_raw >= ar_b0_cut) & (abs_lat0 <= 55.0)
    is_polar = (abs_lat0 > polar_lat_cut) & (~is_ar)
    is_hcs = (~is_ar) & (~is_polar) & (theta_hcs < hcs_cut)
    code[is_ar] = 0
    code[is_polar] = 1
    code[is_hcs] = 3
    return code


TOPO_NAMES = {0: "AR_highB0", 1: "Polar_CH", 2: "LowLat_CH", 3: "Streamer_HCS", -1: "Unmatched"}


def compute_polar_ch_mask(pfss_obj, dlat=3.0, dlon=4.0):
    """Build a photospheric open-field connectivity map at R_ss by tracing a uniform
    source-surface grid down to r=1, then label connected photospheric open regions
    touching the polar caps (|lat| >= 60 deg) with periodic longitude wrapping."""
    lats_ss = np.arange(-87.0, 88.0, dlat)
    lons_ss = np.arange(0.0, 360.0, dlon)
    LL, PP = np.meshgrid(lats_ss, lons_ss, indexing="ij")
    tr = pfss_obj.trace_from_ss(LL.ravel(), PP.ravel(), ds=0.06, max_steps=400)
    ok = tr["converged"]
    la0 = tr["lat0_deg"][ok]
    lo0 = tr["lon0_deg"][ok]

    # Bin footpoints onto a 3x3 deg photospheric grid (60 x 120)
    nla, nlo = 60, 120
    open_grid = np.zeros((nla, nlo), dtype=bool)
    ila = np.clip(np.floor((la0 + 90.0) / 3.0).astype(int), 0, nla - 1)
    ilo = np.floor(lo0 / 3.0).astype(int) % nlo
    open_grid[ila, ilo] = True
    # Mild 1-cell dilation to bridge finite-seed gaps inside continuous CHs
    from scipy.ndimage import binary_dilation
    # Pad periodically in longitude
    pad = np.concatenate([open_grid[:, -1:], open_grid, open_grid[:, :1]], axis=1)
    pad = binary_dilation(pad, iterations=1)
    open_dil = pad[:, 1:-1]

    # Connected components with periodic longitude stitching
    lbl, ncomp = cc_label(open_dil)
    # Merge components touching left (col 0) and right (col -1) edges
    parent = np.arange(ncomp + 1)
    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for r in range(nla):
        cL, cR = lbl[r, 0], lbl[r, -1]
        if cL > 0 and cR > 0:
            rL, rR = find(cL), find(cR)
            if rL != rR:
                parent[rR] = rL
    for c in range(1, ncomp + 1):
        lbl[lbl == c] = find(c)

    # Components touching North (|lat| >= 60 -> rows >= 50) or South (rows < 10) polar caps
    polar_comps = set(np.unique(lbl[:10, :])) | set(np.unique(lbl[50:, :]))
    polar_comps.discard(0)
    polar_mask = np.isin(lbl, list(polar_comps))
    return polar_mask  # shape (60, 120), 3x3 deg bins


def run_ballistic_sign_test(df, gong_maps):
    """Empirically verify ballistic backmapping sign (+Omega*dt vs -Omega*dt vs 0)
    using PFSS vs in-situ Parker-spiral magnetic polarity agreement across all clean SolO intervals."""
    sub = df[df["pol_clean"] & (~df["icme_flag"])].copy()
    # Sample every 3rd hour to make sign check instant (~10s)
    sub = sub.iloc[::3].reset_index(drop=True)
    _, dt_nom = ballistic_ss_lon(sub["sc_lon_deg"].values, sub["r_au"].values, sub["vr"].values, 2.5, sign=+1.0)
    g_idx = match_nearest_gong(sub["t_mid"].values - dt_nom, gong_maps)

    results = {}
    # Group by GONG map
    groups = {}
    for row_i, gi in enumerate(g_idx):
        groups.setdefault(int(gi), []).append(row_i)

    pol_pred = {s: np.zeros(len(sub), dtype=np.int8) for s in (+1.0, 0.0, -1.0)}
    for gi, rows in groups.items():
        pf = SpectralPFSS.from_gong_fits(gong_maps[gi][2], lmax=30, rss=2.5, method="quadrature")
        r_idx = np.array(rows)
        sc_la = sub["sc_lat_deg"].values[r_idx]
        sc_lo = sub["sc_lon_deg"].values[r_idx]
        r_au = sub["r_au"].values[r_idx]
        vr = sub["vr"].values[r_idx]
        th = np.deg2rad(90.0 - sc_la)
        r_arr = np.full(len(r_idx), 2.5)
        for sgn in (+1.0, 0.0, -1.0):
            lon_ss, _ = ballistic_ss_lon(sc_lo, r_au, vr, 2.5, sign=sgn)
            br, _, _ = pf.eval_spherical(r_arr, th, np.deg2rad(lon_ss))
            pol_pred[sgn][r_idx] = np.where(br >= 0.0, 1, -1)

    pol_obs = sub["pol_parker"].values
    for label, sgn in [("correct_plus_Omega_dt", +1.0), ("no_ballistic_0", 0.0), ("wrong_minus_Omega_dt", -1.0)]:
        results[label] = float(np.mean(pol_pred[sgn] == pol_obs))
    print("Ballistic sign verification (PFSS vs in-situ polarity agreement):", results)
    return results


def build_shared_polar_masks(gong_maps, step=20):
    """Pre-build photospheric polar-cap connectivity masks every ~20 days (1 per ~0.75 CR)
    at lmax=30, R_ss=2.5 (shared across SolO and ACE)."""
    t0 = time.time()
    masks = {}
    idxs = list(range(0, len(gong_maps), step))
    if len(gong_maps) - 1 not in idxs:
        idxs.append(len(gong_maps) - 1)
    for gi in idxs:
        pf_pm = SpectralPFSS.from_gong_fits(gong_maps[gi][2], lmax=30, rss=2.5, method="quadrature")
        masks[gi] = compute_polar_ch_mask(pf_pm, dlat=4.0, dlon=5.0)
    print(f"Built {len(masks)} shared photospheric polar-cap connectivity maps in {time.time()-t0:.1f}s")
    return masks


def map_catalogue_ensemble(df, gong_maps, tag="solo", polar_masks=None):
    """Run full 36-member PFSS ensemble (4 R_ss x 3 l_max x 3 v_bal) + epoch shift (+-2d)
    + squashing Q proxy + HCS distance for every row in df."""
    t0 = time.time()
    N = len(df)
    sc_lat = df["sc_lat_deg"].values.astype(np.float64)
    sc_lon = df["sc_lon_deg"].values.astype(np.float64)
    r_au = df["r_au"].values.astype(np.float64)
    vr = df["vr"].values.astype(np.float64)
    t_mid = df["t_mid"].values.astype(np.float64)
    pol_obs = df["pol_parker"].values.astype(np.int8)

    # Launch time at nominal R_ss=2.5 -> nearest GONG map
    _, dt_nom = ballistic_ss_lon(sc_lon, r_au, vr, 2.5, sign=+1.0)
    t_launch = t_mid - dt_nom
    g_idx = match_nearest_gong(t_launch, gong_maps)

    # Storage for 36 ensemble members: indexed (m_idx, N)
    # Order: for ir, rss in enumerate(RSS_GRID): for il, lmax in enumerate(LMAX_GRID): for iv, vf in enumerate(VBAL_GRID)
    M = len(RSS_GRID) * len(LMAX_GRID) * len(VBAL_GRID)
    ens_lat0 = np.full((M, N), np.nan, dtype=np.float32)
    ens_lon0 = np.full((M, N), np.nan, dtype=np.float32)
    ens_b0_raw = np.full((M, N), np.nan, dtype=np.float32)
    ens_b0_spec = np.full((M, N), np.nan, dtype=np.float32)
    ens_fss = np.full((M, N), np.nan, dtype=np.float32)
    ens_pol = np.zeros((M, N), dtype=np.int8)
    ens_hcs = np.full((M, N), np.nan, dtype=np.float32)
    ens_conv = np.zeros((M, N), dtype=bool)

    # Nominal (R_ss=2.5, lmax=60, vf=1.0) extra diagnostics: squashing Q, d_foot_max, epoch shift, polar-cap conn
    nom_logQ = np.full(N, np.nan, dtype=np.float32)
    nom_dfoot = np.full(N, np.nan, dtype=np.float32)
    nom_polar_conn = np.zeros(N, dtype=bool)
    epoch_m2_topo = np.full(N, -1, dtype=np.int8)
    epoch_p2_topo = np.full(N, -1, dtype=np.int8)
    epoch_m2_pol = np.zeros(N, dtype=np.int8)
    epoch_p2_pol = np.zeros(N, dtype=np.int8)

    # Group intervals by nearest GONG map
    groups = {}
    for i, gi in enumerate(g_idx):
        groups.setdefault(int(gi), []).append(i)
    unique_gis = sorted(groups.keys())
    print(f"[{tag}] Mapping N={N} intervals across {len(unique_gis)} daily GONG maps (36 ensemble members each)...")

    pm_keys = np.array(sorted(polar_masks.keys())) if polar_masks else np.array([])

    for k_g, gi in enumerate(unique_gis):
        rows = np.array(groups[gi], dtype=int)
        n_r = len(rows)
        # Decompose GONG map ONCE up to lmax=90
        pf90 = SpectralPFSS.from_gong_fits(gong_maps[gi][2], lmax=90, rss=2.5, method="quadrature")

        # For each R_ss, prepare 3 ballistic speed perturbations simultaneously (3 * n_r seeds)
        for ir, rss in enumerate(RSS_GRID):
            lat_all = np.tile(sc_lat[rows], len(VBAL_GRID))
            lon_parts = [ballistic_ss_lon(sc_lon[rows], r_au[rows], vr[rows] * vf, rss, sign=+1.0)[0] for vf in VBAL_GRID]
            lon_all = np.concatenate(lon_parts)

            # HCS angular distance at lmax=60 for this R_ss (nearly identical across lmax=30,60,90 at R_ss!)
            pf_r60 = pf90.with_params(lmax=60, rss=rss)
            hcs_all = pf_r60.hcs_angular_distance(lat_all, lon_all, n_lat=72, n_lon=144)

            for il, lmax in enumerate(LMAX_GRID):
                pf = pf90.with_params(lmax=lmax, rss=rss)
                # ds=0.04 validated to 6.2e-5 deg median / 0.013 deg max error in pfss_validation.json!
                tr = pf.trace_from_ss(lat_all, lon_all, ds=0.04, max_steps=500)
                for iv in range(len(VBAL_GRID)):
                    m_idx = (ir * len(LMAX_GRID) + il) * len(VBAL_GRID) + iv
                    sl = slice(iv * n_r, (iv + 1) * n_r)
                    ens_lat0[m_idx, rows] = tr["lat0_deg"][sl]
                    ens_lon0[m_idx, rows] = tr["lon0_deg"][sl]
                    ens_b0_raw[m_idx, rows] = tr["br0_raw"][sl]
                    ens_b0_spec[m_idx, rows] = tr["br0_spec"][sl]
                    ens_fss[m_idx, rows] = tr["fss"][sl]
                    ens_pol[m_idx, rows] = tr["polarity"][sl]
                    ens_hcs[m_idx, rows] = hcs_all[sl]
                    ens_conv[m_idx, rows] = tr["converged"][sl]

                # Extra nominal diagnostics at R_ss=2.5, lmax=60, vf=1.0
                if rss == 2.5 and lmax == 60:
                    sl1 = slice(n_r, 2 * n_r)
                    chm = pf.compute_ch_metrics(
                        tr["lat0_deg"][sl1], tr["lon0_deg"][sl1],
                        sc_lat[rows], lon_parts[1], ds=0.04, eps_deg=1.5
                    )
                    # Titov squashing factor proxy: Q = (|dX/dlat|^2 + |dX/dlon|^2) * f_ss
                    Q_val = np.maximum(chm["stretch_norm2"] * np.maximum(tr["fss"][sl1], 1.0), 1.0)
                    nom_logQ[rows] = np.log10(Q_val)
                    nom_dfoot[rows] = chm["d_foot_max_deg"]
                    if polar_masks is not None and len(pm_keys) > 0:
                        nearest_pm = pm_keys[np.argmin(np.abs(pm_keys - gi))]
                        pmask = polar_masks[int(nearest_pm)]
                        ila = np.clip(np.floor((tr["lat0_deg"][sl1] + 90.0) / 3.0).astype(int), 0, 59)
                        ilo = np.floor(tr["lon0_deg"][sl1] / 3.0).astype(int) % 120
                        nom_polar_conn[rows] = pmask[ila, ilo]

        if (k_g + 1) % 50 == 0 or (k_g + 1) == len(unique_gis):
            print(f"[{tag}] Progress {k_g+1}/{len(unique_gis)} maps ({time.time()-t0:.1f}s)", flush=True)

    # Magnetogram epoch sensitivity (+-2 days) at nominal (R_ss=2.5, lmax=60, vf=1.0)
    print(f"[{tag}] Computing magnetogram epoch (+-2 day) sensitivity...")
    for shift_days, out_topo, out_pol in [(-2, epoch_m2_topo, epoch_m2_pol), (+2, epoch_p2_topo, epoch_p2_pol)]:
        g_shift = np.clip(g_idx + shift_days, 0, len(gong_maps) - 1)
        sgroups = {}
        for i, gi in enumerate(g_shift):
            sgroups.setdefault(int(gi), []).append(i)
        for gi, rows in sgroups.items():
            rows = np.array(rows, dtype=int)
            pf = SpectralPFSS.from_gong_fits(gong_maps[gi][2], lmax=60, rss=2.5, method="quadrature")
            lon_ss, _ = ballistic_ss_lon(sc_lon[rows], r_au[rows], vr[rows], 2.5, sign=+1.0)
            tr = pf.trace_from_ss(sc_lat[rows], lon_ss, ds=0.04, max_steps=500)
            hcs = pf.hcs_angular_distance(sc_lat[rows], lon_ss, n_lat=60, n_lon=120)
            out_pol[rows] = tr["polarity"]
            out_topo[rows] = classify_topology_member(np.abs(tr["lat0_deg"]), np.abs(tr["br0_raw"]), hcs)

    # Aggregate 36-member ensemble statistics per interval!
    # Also compute member topology under default cutoffs (AR>=30G, Polar>45deg, HCS<8deg)
    # AND alternative thresholds (AR>=20G, AR>=50G, Polar>50deg, Polar>55deg, HCS<5deg)
    ens_topo = np.zeros((M, N), dtype=np.int8)
    ens_topo_b20 = np.zeros((M, N), dtype=np.int8)
    ens_topo_b50 = np.zeros((M, N), dtype=np.int8)
    ens_topo_p50 = np.zeros((M, N), dtype=np.int8)
    for m in range(M):
        ens_topo[m] = classify_topology_member(np.abs(ens_lat0[m]), np.abs(ens_b0_raw[m]), ens_hcs[m], 30.0, 45.0, 8.0)
        ens_topo_b20[m] = classify_topology_member(np.abs(ens_lat0[m]), np.abs(ens_b0_raw[m]), ens_hcs[m], 20.0, 45.0, 8.0)
        ens_topo_b50[m] = classify_topology_member(np.abs(ens_lat0[m]), np.abs(ens_b0_raw[m]), ens_hcs[m], 50.0, 45.0, 8.0)
        ens_topo_p50[m] = classify_topology_member(np.abs(ens_lat0[m]), np.abs(ens_b0_raw[m]), ens_hcs[m], 30.0, 50.0, 8.0)

    pol_ok = (ens_pol == pol_obs[None, :]) & ens_conv  # (M, N)

    # Nominal index: R_ss=2.5 (ir=2), lmax=60 (il=1), vf=1.0 (iv=1)
    m_nom = (2 * 3 + 1) * 3 + 1

    def summarize_topo_arr(topo_arr):
        modal = np.full(N, -1, dtype=np.int8)
        stab = np.zeros(N, dtype=np.float32)
        gstab = np.zeros(N, dtype=np.float32)
        for i in range(N):
            ok_m = pol_ok[:, i]
            n_ok = int(np.sum(ok_m))
            if n_ok == 0:
                continue
            vals = topo_arr[ok_m, i]
            cnts = np.bincount(vals, minlength=4)
            best = int(np.argmax(cnts))
            modal[i] = best
            stab[i] = cnts[best] / float(n_ok)
            gstab[i] = cnts[best] / float(M)
        return modal, stab, gstab

    modal_topo, topo_stab, global_stab = summarize_topo_arr(ens_topo)
    modal_b20, _, _ = summarize_topo_arr(ens_topo_b20)
    modal_b50, _, _ = summarize_topo_arr(ens_topo_b50)
    modal_p50, _, _ = summarize_topo_arr(ens_topo_p50)

    # Per-interval medians & spreads across polarity-matched ensemble members
    n_pol_match = np.sum(pol_ok, axis=0)
    b0_raw_med = np.full(N, np.nan, dtype=np.float32)
    b0_raw_p75 = np.full(N, np.nan, dtype=np.float32)
    b0_spec_med = np.full(N, np.nan, dtype=np.float32)
    abs_lat0_med = np.full(N, np.nan, dtype=np.float32)
    lat0_med = np.full(N, np.nan, dtype=np.float32)
    fss_med = np.full(N, np.nan, dtype=np.float32)
    hcs_med = np.full(N, np.nan, dtype=np.float32)
    foot_spread_deg = np.full(N, np.nan, dtype=np.float32)
    frac_ar30 = np.full(N, np.nan, dtype=np.float32)
    frac_polar45 = np.full(N, np.nan, dtype=np.float32)
    frac_polar50 = np.full(N, np.nan, dtype=np.float32)
    frac_hcs8 = np.full(N, np.nan, dtype=np.float32)

    for i in range(N):
        ok_m = pol_ok[:, i]
        if not np.any(ok_m):
            continue
        b0r = np.abs(ens_b0_raw[ok_m, i])
        b0s = np.abs(ens_b0_spec[ok_m, i])
        la = ens_lat0[ok_m, i]
        lo = ens_lon0[ok_m, i]
        fs = ens_fss[ok_m, i]
        hc = ens_hcs[ok_m, i]

        b0_raw_med[i] = np.nanmedian(b0r)
        b0_raw_p75[i] = np.nanpercentile(b0r, 75)
        b0_spec_med[i] = np.nanmedian(b0s)
        abs_lat0_med[i] = np.nanmedian(np.abs(la))
        lat0_med[i] = np.nanmedian(la)
        fss_med[i] = np.nanmedian(fs)
        hcs_med[i] = np.nanmedian(hc)
        frac_ar30[i] = np.mean(ens_topo[ok_m, i] == 0)
        frac_polar45[i] = np.mean(ens_topo[ok_m, i] == 1)
        frac_polar50[i] = np.mean(ens_topo_p50[ok_m, i] == 1)
        frac_hcs8[i] = np.mean(ens_topo[ok_m, i] == 3)

        # Spherical footpoint spread (RMS great-circle distance from mean unit vector)
        la_r, lo_r = np.deg2rad(la), np.deg2rad(lo)
        vx = np.cos(la_r) * np.cos(lo_r)
        vy = np.cos(la_r) * np.sin(lo_r)
        vz = np.sin(la_r)
        mx, my, mz = np.mean(vx), np.mean(vy), np.mean(vz)
        mnorm = np.sqrt(mx * mx + my * my + mz * mz)
        if mnorm > 1e-8:
            dots = np.clip((vx * mx + vy * my + vz * mz) / mnorm, -1.0, 1.0)
            foot_spread_deg[i] = np.rad2deg(np.median(np.arccos(dots)))

    # Attach to dataframe
    out = df.copy()
    out["gong_date"] = [gong_maps[gi][1] for gi in g_idx]
    out["n_pol_match"] = n_pol_match
    out["pol_match_frac"] = n_pol_match / float(M)
    out["nom_pol_match"] = pol_ok[m_nom]
    out["nom_topo"] = [TOPO_NAMES[int(c)] if ok else "Unmatched" for c, ok in zip(ens_topo[m_nom], pol_ok[m_nom])]
    out["nom_b0_raw"] = np.abs(ens_b0_raw[m_nom])
    out["nom_lat0"] = ens_lat0[m_nom]
    out["nom_lon0"] = ens_lon0[m_nom]
    out["nom_fss"] = ens_fss[m_nom]
    out["nom_hcs_deg"] = ens_hcs[m_nom]
    out["nom_logQ"] = nom_logQ
    out["nom_dfoot_deg"] = nom_dfoot
    out["nom_polar_conn"] = nom_polar_conn

    # Per-R_ss nominal (lmax=60, vf=1.0) topologies and polarity agreement
    for ir, rss in enumerate(RSS_GRID):
        mr = (ir * 3 + 1) * 3 + 1
        rtag = f"R{int(round(rss*10))}"
        out[f"pol_match_{rtag}"] = pol_ok[mr]
        out[f"topo_{rtag}"] = [TOPO_NAMES[int(c)] if ok else "Unmatched" for c, ok in zip(ens_topo[mr], pol_ok[mr])]
        out[f"b0_{rtag}"] = np.abs(ens_b0_raw[mr])
        out[f"lat0_{rtag}"] = np.abs(ens_lat0[mr])
        out[f"fss_{rtag}"] = ens_fss[mr]

    # Per-lmax nominal (R_ss=2.5, vf=1.0) topologies
    for il, lmax in enumerate(LMAX_GRID):
        ml = (2 * 3 + il) * 3 + 1
        out[f"topo_L{lmax}"] = [TOPO_NAMES[int(c)] if ok else "Unmatched" for c, ok in zip(ens_topo[ml], pol_ok[ml])]

    # Ensemble consensus columns
    out["modal_topo"] = [TOPO_NAMES[int(c)] for c in modal_topo]
    out["modal_topo_b20"] = [TOPO_NAMES[int(c)] for c in modal_b20]
    out["modal_topo_b50"] = [TOPO_NAMES[int(c)] for c in modal_b50]
    out["modal_topo_p50"] = [TOPO_NAMES[int(c)] for c in modal_p50]
    out["topo_stability"] = topo_stab
    out["global_stability"] = global_stab
    out["b0_raw_med"] = b0_raw_med
    out["b0_raw_p75"] = b0_raw_p75
    out["b0_spec_med"] = b0_spec_med
    out["abs_lat0_med"] = abs_lat0_med
    out["lat0_med"] = lat0_med
    out["fss_med"] = fss_med
    out["hcs_med"] = hcs_med
    out["foot_spread_deg"] = foot_spread_deg
    out["frac_ar30"] = frac_ar30
    out["frac_polar45"] = frac_polar45
    out["frac_polar50"] = frac_polar50
    out["frac_hcs8"] = frac_hcs8

    # Magnetogram epoch agreement with nominal
    ep_agree = (
        ((epoch_m2_topo == ens_topo[m_nom]) & (epoch_m2_pol == pol_obs)).astype(int)
        + ((epoch_p2_topo == ens_topo[m_nom]) & (epoch_p2_pol == pol_obs)).astype(int)
    ) / 2.0
    out["epoch_pm2d_agree"] = ep_agree

    # Save full ensemble arrays in .tmp for any downstream audit, and mapped CSV
    np.savez_compressed(
        os.path.join(TMP_DIR, f"{tag}_pfss_ensemble_raw.npz"),
        ens_lat0=ens_lat0, ens_lon0=ens_lon0, ens_b0_raw=ens_b0_raw, ens_b0_spec=ens_b0_spec,
        ens_fss=ens_fss, ens_pol=ens_pol, ens_hcs=ens_hcs, ens_topo=ens_topo, pol_ok=pol_ok,
    )
    out_csv = os.path.join(TMP_DIR, f"{tag}_mapped_catalogue.csv")
    out.to_csv(out_csv, index=False)
    print(f"[{tag}] Done in {time.time()-t0:.1f}s! Saved {out_csv}")
    print(f"[{tag}] Nominal (R=2.5, L=60) polarity agreement (pol_clean & non-ICME): "
          f"{out[out['pol_clean'] & (~out['icme_flag'])]['nom_pol_match'].mean():.4f}")
    print(f"[{tag}] Ensemble >=18/36 pol-match fraction (pol_clean & non-ICME): "
          f"{(out[out['pol_clean'] & (~out['icme_flag'])]['n_pol_match'] >= 18).mean():.4f}")
    return out


if __name__ == "__main__":
    gong_maps = list_gong_maps()
    print(f"Found {len(gong_maps)} daily GONG mrzqs maps ({gong_maps[0][1]}..{gong_maps[-1][1]})")

    df_solo = pd.read_csv(os.path.join(TMP_DIR, "solo_1hr_catalogue.csv"))
    sign_res = run_ballistic_sign_test(df_solo, gong_maps)
    with open(os.path.join(SUB_DIR, "ballistic_sign_check.json"), "w") as f:
        json.dump(sign_res, f, indent=2)

    shared_pm = build_shared_polar_masks(gong_maps, step=20)
    map_catalogue_ensemble(df_solo, gong_maps, tag="solo", polar_masks=shared_pm)

    df_ace = pd.read_csv(os.path.join(TMP_DIR, "ace_2hr_catalogue.csv"))
    map_catalogue_ensemble(df_ace, gong_maps, tag="ace", polar_masks=shared_pm)
