#!/usr/bin/env python3
"""Fetch compact low-rate PSP context data (position, MAG 1-min, SPAN-i L3, SPC L3, SQTN)
for Encounters E01-E24 using NASA CDAWeb HAPI and build 6-minute candidate interval table."""

import os
import json
import time
import argparse
import urllib.request
import urllib.parse
from datetime import datetime, timedelta, timezone
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd

# Exact perihelion window start/end from Li, Shi & Ding (2026, arXiv:2607.10516) Table 1
ENCOUNTERS = {
    1:  ("2018-10-31T11:56:00Z", "2018-11-11T18:58:00Z"),
    2:  ("2019-03-30T07:08:00Z", "2019-04-10T14:10:00Z"),
    3:  ("2019-08-27T02:19:00Z", "2019-09-07T09:21:00Z"),
    4:  ("2020-01-23T14:00:00Z", "2020-02-04T05:14:00Z"),
    5:  ("2020-06-01T12:46:00Z", "2020-06-13T03:59:00Z"),
    6:  ("2020-09-21T18:43:00Z", "2020-10-02T23:48:00Z"),
    7:  ("2021-01-12T03:06:00Z", "2021-01-23T08:12:00Z"),
    8:  ("2021-04-24T00:09:00Z", "2021-05-04T17:24:00Z"),
    9:  ("2021-08-04T10:33:00Z", "2021-08-15T03:47:00Z"),
    10: ("2021-11-16T04:19:00Z", "2021-11-26T12:31:00Z"),
    11: ("2022-02-20T11:29:00Z", "2022-03-02T19:41:00Z"),
    12: ("2022-05-27T18:43:00Z", "2022-06-07T02:56:00Z"),
    13: ("2022-09-01T01:57:00Z", "2022-09-11T10:09:00Z"),
    14: ("2022-12-06T09:09:00Z", "2022-12-16T17:22:00Z"),
    15: ("2023-03-12T16:24:00Z", "2023-03-23T00:37:00Z"),
    16: ("2023-06-16T23:39:00Z", "2023-06-27T07:52:00Z"),
    17: ("2023-09-22T22:47:00Z", "2023-10-03T00:09:00Z"),
    18: ("2023-12-24T00:14:00Z", "2024-01-03T01:36:00Z"),
    19: ("2024-03-25T01:40:00Z", "2024-04-03T18:48:00Z"),
    20: ("2024-06-25T03:06:00Z", "2024-07-05T04:28:00Z"),
    21: ("2024-09-25T04:33:00Z", "2024-10-05T05:55:00Z"),
    22: ("2024-12-19T14:19:00Z", "2024-12-29T09:28:00Z"),
    23: ("2025-03-18T01:08:00Z", "2025-03-27T20:17:00Z"),
    24: ("2025-06-14T11:57:00Z", "2025-06-24T07:06:00Z"),
}

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
HAPI_BASE = "https://cdaweb.gsfc.nasa.gov/hapi"
OUT_DIR = os.path.join(SCRIPT_DIR, "data")

M_P = 1.67262192369e-27
E_CH = 1.602176634e-19
MU_0 = 4.0 * np.pi * 1e-7
AU_KM = 1.495978707e8
R_SUN_KM = 6.957e5
OMEGA_SUN = 2.865e-6  # sidereal rad/s (~25.38d)


def parse_iso(s):
    return datetime.fromisoformat(s.replace("Z", "+00:00"))


def fmt_iso(dt):
    return dt.astimezone(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def get_ordered_params(dataset, wanted):
    with urllib.request.urlopen(f"{HAPI_BASE}/info?id={dataset}", timeout=20) as r:
        info = json.loads(r.read())
    schema = [p["name"] for p in info["parameters"]]
    chosen = [nm for nm in schema if nm in wanted]
    meta = {p["name"]: p for p in info["parameters"] if p["name"] in chosen}
    return chosen, meta


def hapi_fetch_csv(dataset, params, tmin, tmax, retries=5):
    q = urllib.parse.urlencode({
        "id": dataset,
        "parameters": ",".join(params),
        "time.min": tmin,
        "time.max": tmax,
        "format": "csv",
    })
    url = f"{HAPI_BASE}/data?{q}"
    for k in range(retries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                txt = r.read().decode("utf-8", errors="replace")
            if '"status"' in txt[:200] and "HAPI error" in txt[:200]:
                raise RuntimeError(f"HAPI error for {dataset} {tmin}..{tmax}: {txt[:200]}")
            return txt
        except Exception as e:
            if k == retries - 1:
                raise
            time.sleep(1.5 * (k + 1))


def parse_hapi_csv(txt, meta_list):
    """Parse CSV rows (no header) into (timestamps_unix_s, dict of 2D/1D float arrays)."""
    if not txt or txt.lstrip().startswith("{"):
        return np.array([], dtype=np.float64), {}
    lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
    if not lines:
        return np.array([], dtype=np.float64), {}
    # Compute column slices
    cols = {}
    idx = 1
    for p in meta_list[1:]:
        sz = p.get("size")
        w = int(np.prod(sz)) if sz else 1
        cols[p["name"]] = (idx, idx + w, w)
        idx += w
    nrows = len(lines)
    ts = np.empty(nrows, dtype=np.float64)
    arr = np.full((nrows, idx - 1), np.nan, dtype=np.float64)
    # Use pandas fast csv parsing on numeric part
    import io
    df = pd.read_csv(io.StringIO("\n".join(lines)), header=None, na_values=["NaN", "nan", "-1.0E31", "-1e31", "-1.0e+31"])
    t_series = pd.to_datetime(df.iloc[:, 0], utc=True, errors="coerce")
    ts = (t_series - pd.Timestamp("1970-01-01", tz="UTC")).dt.total_seconds().to_numpy(dtype=np.float64)
    raw = df.iloc[:, 1:].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=np.float64)
    out = {}
    for nm, (c0, c1, w) in cols.items():
        sub = raw[:, c0-1:c1-1]
        sub[np.abs(sub) > 1e25] = np.nan
        out[nm] = sub[:, 0] if w == 1 else sub
    return ts, out


def process_encounter(enc, schemas):
    t_start_full, t_end_full = ENCOUNTERS[enc]
    dt0, dt1 = parse_iso(t_start_full), parse_iso(t_end_full)
    # Use central 8 days (or full window if shorter) — captures both perihelion (<15-35 Rs) and flanks (35-55 Rs)!
    tmid = dt0 + (dt1 - dt0) / 2
    half = min((dt1 - dt0) / 2, timedelta(days=4))
    w0, w1 = fmt_iso(tmid - half), fmt_iso(tmid + half)
    # Fetch in 2-day chunks to stay gentle on HAPI timeouts
    chunks = []
    cur = tmid - half
    end = tmid + half
    while cur < end:
        nxt = min(cur + timedelta(days=2), end)
        chunks.append((fmt_iso(cur), fmt_iso(nxt)))
        cur = nxt

    # 1. Position
    p_names, p_meta = schemas["pos"]
    pos_txt = hapi_fetch_csv("PSP_HELIO1HR_POSITION", p_names, w0, w1)
    t_pos, d_pos = parse_hapi_csv(pos_txt, [p_meta[n] for n in p_names])
    if len(t_pos) < 3:
        return pd.DataFrame()
    # Compute spacecraft RTN velocity roughly from HG_LON/RAD_AU (fallback for E01)
    r_km = d_pos["RAD_AU"] * AU_KM
    # Unwrap HG_LON (deg) -> Carrington longitude decreases when prograde faster than Sun
    lon_rad = np.unwrap(np.deg2rad(d_pos["HG_LON"]))
    lat_rad = np.deg2rad(d_pos["HG_LAT"])
    v_sc_r_approx = np.gradient(r_km, t_pos)
    v_sc_t_approx = r_km * np.cos(lat_rad) * (np.gradient(lon_rad, t_pos) + OMEGA_SUN)
    v_sc_n_approx = r_km * np.gradient(lat_rad, t_pos)

    # 2. MAG 1min
    m_names, m_meta = schemas["mag1m"]
    mag_txt = hapi_fetch_csv("PSP_FLD_L2_MAG_RTN_1MIN", m_names, w0, w1)
    t_mag, d_mag = parse_hapi_csv(mag_txt, [m_meta[n] for n in m_names])
    B_1m = d_mag.get("psp_fld_l2_mag_RTN_1min", np.empty((0, 3)))

    # 3. SQTN (try V1V2; also V3V4 if E>=21 and V1V2 sparse)
    q_names, q_meta = schemas["sqtn1"]
    ts_q, ne_q, te_q = [], [], []
    for c0, c1 in chunks:
        txt = hapi_fetch_csv("PSP_FLD_L3_SQTN_RFS_V1V2", q_names, c0, c1)
        tq, dq = parse_hapi_csv(txt, [q_meta[n] for n in q_names])
        if len(tq) > 0:
            ts_q.append(tq)
            ne_raw = dq["electron_density"].copy()
            if "density_quality_flag" in dq:
                dqf = dq["density_quality_flag"]
                ne_raw[(np.isfinite(dqf)) & (dqf == 0)] = np.nan
            ne_q.append(ne_raw)
            te_q.append(dq["electron_core_temperature"])
    if ts_q:
        t_qtn = np.concatenate(ts_q)
        n_qtn = np.concatenate(ne_q)
        t_e_qtn = np.concatenate(te_q)
        # Keep only valid positive entries
        n_qtn[(n_qtn <= 0) | (n_qtn > 1e6)] = np.nan
        t_e_qtn[(t_e_qtn <= 0) | (t_e_qtn > 1e4)] = np.nan
    else:
        t_qtn = np.array([]); n_qtn = np.array([]); t_e_qtn = np.array([])

    # If SQTN V1V2 has very few finite points and enc >= 8, supplement with V3V4
    if np.isfinite(n_qtn).sum() < 500 and enc >= 8:
        q3_names, q3_meta = schemas["sqtn3"]
        ts3, ne3, te3 = [], [], []
        for c0, c1 in chunks:
            try:
                txt = hapi_fetch_csv("PSP_FLD_L3_SQTN_RFS_V3V4", q3_names, c0, c1)
                tq, dq = parse_hapi_csv(txt, [q3_meta[n] for n in q3_names])
                if len(tq) > 0:
                    ts3.append(tq); ne3.append(dq["electron_density"]); te3.append(dq["electron_core_temperature"])
            except Exception:
                pass
        if ts3:
            t_q3 = np.concatenate(ts3); n_q3 = np.concatenate(ne3); te_q3 = np.concatenate(te3)
            n_q3[(n_q3 <= 0) | (n_q3 > 1e6)] = np.nan
            te_q3[(te_q3 <= 0) | (te_q3 > 1e4)] = np.nan
            if np.isfinite(n_q3).sum() > np.isfinite(n_qtn).sum():
                t_qtn, n_qtn, t_e_qtn = t_q3, n_q3, te_q3

    # 4. Plasma moments (SPAN-i for E02-E24; SPC for E01)
    if enc >= 2:
        s_names, s_meta = schemas["spi"]
        ts_p, n_p, v_p, v_sc, T_iso, T_perp, T_par, qf_p = [], [], [], [], [], [], [], []
        for c0, c1 in chunks:
            txt = hapi_fetch_csv("PSP_SWP_SPI_SF00_L3_MOM", s_names, c0, c1)
            tp, dp = parse_hapi_csv(txt, [s_meta[n] for n in s_names])
            if len(tp) == 0:
                continue
            dens = dp["DENS"]
            dens[(dens <= 0) | (dens > 1e6)] = np.nan
            vel = dp["VEL_RTN_SUN"]
            vsc = dp["SC_VEL_RTN_SUN"]
            temp = dp["TEMP"]
            temp[(temp <= 0) | (temp > 1e4)] = np.nan
            tt = dp["T_TENSOR_INST"]   # [Txx, Tyy, Tzz, Txy, Txz, Tyz]
            bi = dp["MAGF_INST"]
            bn = np.linalg.norm(bi, axis=1, keepdims=True)
            bhat = np.where(bn > 0, bi / np.where(bn > 0, bn, 1.0), np.nan)
            # T_par = bhat^T T bhat
            tpar = (tt[:,0]*bhat[:,0]**2 + tt[:,1]*bhat[:,1]**2 + tt[:,2]*bhat[:,2]**2 +
                    2*(tt[:,3]*bhat[:,0]*bhat[:,1] + tt[:,4]*bhat[:,0]*bhat[:,2] + tt[:,5]*bhat[:,1]*bhat[:,2]))
            tr = tt[:,0] + tt[:,1] + tt[:,2]
            tperp = 0.5 * (tr - tpar)
            tpar[(tpar <= 0) | (tpar > 1e4)] = np.nan
            tperp[(tperp <= 0) | (tperp > 1e4)] = np.nan
            ts_p.append(tp); n_p.append(dens); v_p.append(vel); v_sc.append(vsc)
            T_iso.append(temp); T_perp.append(tperp); T_par.append(tpar)
            qf_p.append(dp["QUALITY_FLAG"])
        if not ts_p:
            return pd.DataFrame()
        t_pl = np.concatenate(ts_p); n_pl = np.concatenate(n_p)
        v_pl = np.concatenate(v_p); v_sc_pl = np.concatenate(v_sc)
        T_iso_pl = np.concatenate(T_iso); T_perp_pl = np.concatenate(T_perp); T_par_pl = np.concatenate(T_par)
        src = "SPI"
    else:
        c_names, c_meta = schemas["spc"]
        ts_p, n_p, v_p, T_iso = [], [], [], []
        for c0, c1 in chunks:
            txt = hapi_fetch_csv("PSP_SWP_SPC_L3I", c_names, c0, c1)
            tp, dp = parse_hapi_csv(txt, [c_meta[n] for n in c_names])
            if len(tp) == 0:
                continue
            gf = dp["general_flag"]
            dens = dp["np_moment_gd"].copy()
            vel = dp["vp_moment_RTN_gd"].copy()
            wp = dp["wp_moment_gd"].copy() # most probable radial thermal speed km/s => T_eV = 0.5*m_p*wp^2/e
            bad = (gf != 0) | (dens <= 0) | (dens > 1e6) | (wp <= 0) | (wp > 1e3)
            dens[bad] = np.nan; vel[bad] = np.nan; wp[bad] = np.nan
            t_ev = 0.5 * M_P * (wp * 1e3)**2 / E_CH
            ts_p.append(tp); n_p.append(dens); v_p.append(vel); T_iso.append(t_ev)
        if not ts_p:
            return pd.DataFrame()
        t_pl = np.concatenate(ts_p); n_pl = np.concatenate(n_p); v_pl = np.concatenate(v_p)
        T_iso_pl = np.concatenate(T_iso); T_perp_pl = T_iso_pl.copy(); T_par_pl = T_iso_pl.copy()
        v_sc_pl = np.column_stack([
            np.interp(t_pl, t_pos, v_sc_r_approx),
            np.interp(t_pl, t_pos, v_sc_t_approx),
            np.interp(t_pl, t_pos, v_sc_n_approx),
        ])
        src = "SPC"

    # Bin into non-overlapping 6-minute (360 s) windows aligned to UTC epoch
    t0_s = np.floor((tmid - half).timestamp() / 360.0) * 360.0
    t1_s = np.ceil((tmid + half).timestamp() / 360.0) * 360.0
    edges = np.arange(t0_s, t1_s + 1.0, 360.0)
    nwin = len(edges) - 1
    rows = []
    # Precompute bin indices for speed
    idx_m = np.searchsorted(edges, t_mag) - 1 if len(t_mag) else np.array([], dtype=int)
    idx_p = np.searchsorted(edges, t_pl) - 1
    idx_q = np.searchsorted(edges, t_qtn) - 1 if len(t_qtn) else np.array([], dtype=int)

    # Group via argsort
    def group_slices(idx_arr, nwin):
        order = np.argsort(idx_arr)
        s = idx_arr[order]
        starts = np.searchsorted(s, np.arange(nwin))
        ends = np.searchsorted(s, np.arange(nwin) + 1)
        return order, starts, ends

    om, sm, em = group_slices(idx_m, nwin) if len(idx_m) else (None, None, None)
    op, sp_, ep_ = group_slices(idx_p, nwin)
    oq, sq, eq = group_slices(idx_q, nwin) if len(idx_q) else (None, None, None)

    for i in range(nwin):
        wt0 = edges[i]
        wtm = wt0 + 180.0
        # Position
        r_rs = float(np.interp(wtm, t_pos, r_km)) / R_SUN_KM
        hg_lon = float(np.interp(wtm, t_pos, lon_rad))
        hg_lat = float(np.interp(wtm, t_pos, lat_rad))
        # MAG 1min
        if om is None or em[i] - sm[i] < 4:
            continue
        bwin = B_1m[om[sm[i]:em[i]]]
        bwin = bwin[np.isfinite(bwin).all(axis=1)]
        if len(bwin) < 4:
            continue
        B0_vec = np.nanmean(bwin, axis=0)
        B0 = float(np.linalg.norm(B0_vec))
        B_mag_mean = float(np.mean(np.linalg.norm(bwin, axis=1)))
        dB_1m = float(np.sqrt(np.sum(np.var(bwin, axis=0))))
        if not np.isfinite(B0) or B0 <= 0.5:
            continue
        # Plasma
        pi_ = op[sp_[i]:ep_[i]]
        if len(pi_) < 5:
            continue
        np_w = n_pl[pi_]
        vp_w = v_pl[pi_]
        vs_w = v_sc_pl[pi_]
        ti_w = T_iso_pl[pi_]
        tpe_w = T_perp_pl[pi_]
        tpa_w = T_par_pl[pi_]
        good_v = np.isfinite(vp_w).all(axis=1) & np.isfinite(np_w) & np.isfinite(ti_w)
        # Estimate expected count in 360s: SPI ~3.5s (103) or 7s (51), SPC ~0.44s (800) or 0.87s (410)
        frac_p = float(np.sum(good_v)) / max(len(pi_), 1)
        if np.sum(good_v) < 5 or frac_p < 0.80:
            continue
        n_spi = float(np.nanmedian(np_w[good_v]))
        v_sw_vec = np.nanmedian(vp_w[good_v], axis=0)
        v_sc_vec = np.nanmedian(vs_w[good_v], axis=0)
        v_rel_vec = v_sw_vec - v_sc_vec
        V_sw = float(np.linalg.norm(v_sw_vec))
        V_rel = float(np.linalg.norm(v_rel_vec))
        Tp_iso = float(np.nanmedian(ti_w[good_v]))
        Tp_perp = float(np.nanmedian(tpe_w[np.isfinite(tpe_w)])) if np.isfinite(tpe_w).sum() >= 3 else Tp_iso
        Tp_par = float(np.nanmedian(tpa_w[np.isfinite(tpa_w)])) if np.isfinite(tpa_w).sum() >= 3 else Tp_iso
        # QTN
        if oq is not None and eq[i] > sq[i]:
            qi_ = oq[sq[i]:eq[i]]
            nq_ok = n_qtn[qi_][np.isfinite(n_qtn[qi_])]
            te_ok = t_e_qtn[qi_][np.isfinite(t_e_qtn[qi_])]
            n_qtn_med = float(np.median(nq_ok)) if len(nq_ok) >= 3 else np.nan
            Te_med = float(np.median(te_ok)) if len(te_ok) >= 3 else np.nan
        else:
            n_qtn_med = np.nan; Te_med = np.nan
        n_use = n_qtn_med if np.isfinite(n_qtn_med) else n_spi
        fov_ratio = n_spi / n_qtn_med if (np.isfinite(n_qtn_med) and n_qtn_med > 0) else np.nan
        # Angle theta_BV between V_rel and B0 (fold to [0, 90])
        cos_th = abs(float(np.dot(v_rel_vec, B0_vec))) / (V_rel * B0)
        theta_bv = float(np.rad2deg(np.arccos(np.clip(cos_th, 0.0, 1.0))))
        cos_th_sw = abs(float(np.dot(v_sw_vec, B0_vec))) / (V_sw * B0)
        theta_bv_sw = float(np.rad2deg(np.arccos(np.clip(cos_th_sw, 0.0, 1.0))))
        # Plasma scales
        B_T = B0 * 1e-9
        n_m3 = n_use * 1e6
        v_th_perp = np.sqrt(2.0 * Tp_perp * E_CH / M_P)   # m/s
        v_th_iso = np.sqrt(2.0 * Tp_iso * E_CH / M_P)
        Omega_ci = E_CH * B_T / M_P
        rho_i_perp_km = (v_th_perp / Omega_ci) / 1e3
        rho_i_iso_km = (v_th_iso / Omega_ci) / 1e3
        d_i_km = np.sqrt(M_P / (MU_0 * n_m3 * E_CH**2)) / 1e3
        v_A_kms = (B_T / np.sqrt(MU_0 * n_m3 * M_P)) / 1e3
        beta_i = 2.0 * MU_0 * n_m3 * Tp_iso * E_CH / (B_T**2)
        beta_i_perp = 2.0 * MU_0 * n_m3 * Tp_perp * E_CH / (B_T**2)
        tau_ie = Tp_iso / Te_med if (np.isfinite(Te_med) and Te_med > 0) else np.nan
        # Coarse 7s sigma_c / sigma_r (will be recomputed at MAG res later)
        rows.append({
            "enc": enc, "src": src, "t0": wt0,
            "t0_iso": datetime.fromtimestamp(wt0, tz=timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            "r_rs": r_rs, "hg_lon_deg": np.rad2deg(hg_lon) % 360.0, "hg_lat_deg": np.rad2deg(hg_lat),
            "B0_nT": B0, "Bmag_nT": B_mag_mean, "BR_nT": B0_vec[0], "BT_nT": B0_vec[1], "BN_nT": B0_vec[2],
            "dB_1m_nT": dB_1m, "n_spi_cm3": n_spi, "n_qtn_cm3": n_qtn_med, "fov_ratio": fov_ratio,
            "V_sw_kms": V_sw, "V_rel_kms": V_rel, "VR_kms": v_sw_vec[0],
            "V_sc_R": v_sc_vec[0], "V_sc_T": v_sc_vec[1], "V_sc_N": v_sc_vec[2],
            "theta_bv_deg": theta_bv, "theta_bv_sw_deg": theta_bv_sw,
            "Tp_iso_eV": Tp_iso, "Tp_perp_eV": Tp_perp, "Tp_par_eV": Tp_par, "Te_eV": Te_med,
            "tau_ie": tau_ie, "rho_i_perp_km": rho_i_perp_km, "rho_i_iso_km": rho_i_iso_km,
            "d_i_km": d_i_km, "v_A_kms": v_A_kms, "beta_i": beta_i, "beta_i_perp": beta_i_perp,
            "conv_fac_s": 2.0 * np.pi * rho_i_perp_km / V_rel,
            "f_rho_perp_hz": V_rel * np.sin(np.deg2rad(theta_bv)) / (2.0 * np.pi * rho_i_perp_km),
            "f_rho_tot_hz": V_rel / (2.0 * np.pi * rho_i_perp_km),
            "n_pl_pts": int(np.sum(good_v)), "frac_pl": frac_p,
        })
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description="Fetch low-rate PSP E01-E24 context via CDAWeb HAPI.")
    ap.add_argument("--out-dir", type=str, default=OUT_DIR)
    args = ap.parse_args()
    os.makedirs(args.out_dir, exist_ok=True)

    t0 = time.time()
    schemas = {
        "pos":   get_ordered_params("PSP_HELIO1HR_POSITION", {"Time", "RAD_AU", "HG_LAT", "HG_LON"}),
        "mag1m": get_ordered_params("PSP_FLD_L2_MAG_RTN_1MIN", {"Time", "psp_fld_l2_mag_RTN_1min"}),
        "sqtn1": get_ordered_params("PSP_FLD_L3_SQTN_RFS_V1V2", {"Time", "electron_density", "electron_core_temperature"}),
        "sqtn3": get_ordered_params("PSP_FLD_L3_SQTN_RFS_V3V4", {"Time", "electron_density", "electron_core_temperature"}),
        "spi":   get_ordered_params("PSP_SWP_SPI_SF00_L3_MOM", {"Time", "QUALITY_FLAG", "DENS", "VEL_RTN_SUN", "SC_VEL_RTN_SUN", "TEMP", "T_TENSOR_INST", "MAGF_INST"}),
        "spc":   get_ordered_params("PSP_SWP_SPC_L3I", {"Time", "general_flag", "np_moment_gd", "vp_moment_RTN_gd", "wp_moment_gd"}),
    }
    print("Schemas fetched:", {k: v[0] for k, v in schemas.items()})
    dfs = []
    # I/O-bound ThreadPool (minimal CPU)
    with ThreadPoolExecutor(max_workers=4) as ex:
        futs = {ex.submit(process_encounter, enc, schemas): enc for enc in range(1, 25)}
        for fut in as_completed(futs):
            enc = futs[fut]
            try:
                df = fut.result()
                dfs.append(df)
                nfov = int((df["fov_ratio"] > 0.1).sum()) if len(df) else 0
                nqtn = int(df["n_qtn_cm3"].notna().sum()) if len(df) else 0
                print(f"E{enc:02d}: {len(df):4d} windows | QTN={nqtn:4d} | FOV>0.1={nfov:4d} | r=[{df['r_rs'].min() if len(df) else 0:.1f},{df['r_rs'].max() if len(df) else 0:.1f}] Rs | dt={time.time()-t0:.1f}s")
            except Exception as e:
                print(f"E{enc:02d} ERR: {e}")
    all_df = pd.concat([d for d in dfs if len(d)], ignore_index=True)
    all_df.sort_values(["enc", "t0"], inplace=True)
    out_path = os.path.join(args.out_dir, "context_6min_E01_E24.csv.gz")
    all_df.to_csv(out_path, index=False, compression="gzip")
    print(f"\nDONE in {time.time()-t0:.1f}s -> {out_path} ({len(all_df)} rows across {all_df['enc'].nunique()} encounters)")
    good = all_df[(all_df["n_qtn_cm3"].notna()) & (all_df["fov_ratio"] > 0.1)]
    print(f"Valid QTN + FOV>0.1: {len(good)} windows | beta_i<=0.5: {(good['beta_i']<=0.5).sum()} | r min={good['r_rs'].min():.2f} Rs")


if __name__ == "__main__":
    main()
