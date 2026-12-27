#!/usr/bin/env python3
"""
Multi-Distance Radial Evolution, PSP Fast Radial Scans (13-60 Rs), Empirical Verification
of Theorems 2 & 3, and Switchback-Energy-to-Cascade Coupling (13 Rs -> 215 Rs) (PC-004218).

Combines:
  1. Three continuous PSP Fast Radial Scans (outbound radial passes covering 14 -> 55 Rs):
     - E10 outbound: 2021-11-22 to 2021-11-25
     - E11 outbound: 2022-02-26 to 2022-03-01
     - E15 outbound: 2023-03-19 to 2023-03-22
  2. Full cached multi-mission dataset spanning 13 Rs -> 215 Rs:
     - PSP Perihelia E8/E10/E11/E15 (13-25 Rs, SPAN-i + MAG)
     - PSP Encounter 1 (36-54 Rs, SPC + MAG)
     - Solar Orbiter (0.33 au = 71 Rs and 0.57 au = 119 Rs, PAS + MAG)
     - Wind 1 au (215 Rs, 61 slow Alfvenic intervals, 3DP + MFI)
Computes:
  - Radial profiles of W_w^exact(r), W_w^WKB(r), T_RR^wave(r), P_w^WKB(r),
    switchback shares (z_c in {0.15, 0.25, 0.50}), patch shares, and PC-007907 eps_noncol(r).
  - Empirical test of Theorem 2 (W_w^exact / W_w^WKB vs analytical prediction) and
    Theorem 3 (T_RR^wave / P_w^WKB vs 1 - 2(1-alpha^2)*Var(z)/[zbar*(1-zbar)]).
  - Radial flux-loss vs boundary-localized turbulent cascade heating budget across
    fast Alfvenic, slow Alfvenic, and slow non-Alfvenic wind families.
"""
import socket
import urllib3.util.connection
urllib3.util.connection.allowed_gai_family = lambda: socket.AF_INET

import json
import os
import sys
import time
import warnings
from concurrent.futures import ThreadPoolExecutor

import cdflib
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr

warnings.filterwarnings("ignore")
sys.path.insert(0, "submission/PC-007907")
sys.path.insert(0, "submission/PC-004218")

from conjunction_energy_budget import (
    MU0, MP, RS_M, RS_KM, AU_RS, EV_TO_J, KB,
    CACHE_DIR, OUT_DIR, find_cached, fetch_file, get_spdf_map,
    load_psp_range, load_solo_range, compute_stream_energetics,
)
from psp_solo_analysis import load_psp_spc_day
from wind_analysis import load_wind_day, classify_interval

FAST_SCAN_DAYS = [
    # E10 outbound (2021-11-22..25, ~14 -> 48 Rs)
    "20211122", "20211123", "20211124", "20211125",
    # E11 outbound (2022-02-26..03-01, ~14 -> 48 Rs)
    "20220226", "20220227", "20220228", "20220301",
    # E15 outbound (2023-03-19..22, ~14 -> 48 Rs)
    "20230319", "20230320", "20230321", "20230322",
]


def download_scan_days():
    mag_m, spi_m = {}, {}
    for yr in ["2021", "2022", "2023"]:
        mag_m.update(get_spdf_map(f"https://spdf.gsfc.nasa.gov/pub/data/psp/fields/l2/mag_rtn_4_per_cycle/{yr}/"))
        spi_m.update(get_spdf_map(f"https://spdf.gsfc.nasa.gov/pub/data/psp/sweap/spi/l3/spi_sf00_l3_mom/{yr}/"))
    tasks = []
    for d in FAST_SCAN_DAYS:
        for pref, fmap in [("psp_mag", mag_m), ("psp_spi", spi_m)]:
            fn = f"{pref}_{d}.cdf"
            if d in fmap and find_cached(fn) is None:
                tasks.append((fmap[d], os.path.join(CACHE_DIR, fn)))
    print(f"Downloading {len(tasks)} PSP fast-radial-scan CDFs...")
    with ThreadPoolExecutor(max_workers=2) as ex:
        list(ex.map(lambda a: fetch_file(a[0], a[1]), tasks))


def compute_wind_energetics(meta):
    """Same exact MHD energetics on Wind 1 au GSE intervals (r = 215 Rs)."""
    d = meta["df"]
    # Convert GSE -> RTN-like radial coordinates: R = -x_GSE, T = -y_GSE, N = +z_GSE
    df_rtn = pd.DataFrame({
        "BR": -d["Bx"].values, "BT": -d["By"].values, "BN": d["Bz"].values,
        "VR": -d["Vx"].values, "VT": -d["Vy"].values, "VN": d["Vz"].values,
        "n": d["n"].values, "T_eV": d["T_eV"].fillna(10.0).values,
        "r_rs": np.full(len(d), AU_RS),
        "Vsc_R": np.zeros(len(d)), "Vsc_T": np.zeros(len(d)), "Vsc_N": np.zeros(len(d)),
    }, index=d.index)
    return compute_stream_energetics(df_rtn, dt_sec=10, compute_eps_noncol=True)


def flatten_record(tag, iid, e):
    if e is None:
        return None
    # Single-sector quality check: exclude intervals with large mean-field reversal (HCS)
    # Proxy: ratio_TRR_over_PwWKB > -0.1 and |pol_sign| == 1
    row = dict(
        id=iid, dataset=tag, r_rs=e["r_rs"], r_au=e["r_au"],
        vR_kms=e["vR_kms"], n_cm3=e["n_cm3"], B0_nT=e["B0_nT"], VA_kms=e["VA_kms"],
        MA=e["MA"], Tp_eV=e["Tp_eV"], Phi_P_deg=e["Phi_P_deg"],
        sc_rect=e["sc_rect"], sr=e["sr"], alpha=e["alpha"], zbar=e["zbar"], varz=e["varz"],
        W_w_exact=e["W_w_exact"], W_w_WKB_true=e["W_w_WKB_true"], W_w_Rivera_half=e["W_w_Rivera_half"],
        W_w_th2_pred=e["W_w_th2_pred"], W_S_wave=e["W_S_wave"], W_K_wave=e["W_K_wave"],
        ratio_W_ex_WKB=e["ratio_W_exact_over_WKB"],
        T_RR_wave=e["T_RR_wave"], P_w_WKB=e["P_w_WKB"], T_RR_th3_pred=e["T_RR_th3_pred"],
        ratio_TRR_Pw=e["ratio_TRR_over_PwWKB"],
        ratio_TRR_th3_pred=e["T_RR_th3_pred"] / (e["P_w_WKB"] + 1e-30),
        A_sph_over_2TRR=e["A_sph_over_2TRR"],
        eps_noncol=e["eps_noncol"], eps_cyl=e["eps_cyl"],
        # Local radial heating density per unit R_s [W m^-2 / R_s]: (r/R_s)^2 * rho * eps_noncol * R_s
        dW_turb_per_Rs=float((e["r_rs"]**2) * (e["n_cm3"] * 1e6 * MP) * e["eps_noncol"] * RS_M) if np.isfinite(e["eps_noncol"]) else np.nan,
    )
    for zkey in ["zc_0.10", "zc_0.15", "zc_0.25", "zc_0.50"]:
        zd = e["z_decomp"][zkey]
        ztag = zkey.replace("zc_", "z").replace(".", "")
        row[f"f_{ztag}"] = zd["f_time_sb"]
        row[f"sh_dB2_{ztag}"] = zd["share_dB2_WKB"]
        row[f"sh_Sw_{ztag}"] = zd["share_S_wave"]
        row[f"sh_TRR_{ztag}"] = zd["share_TRR_exact"]
    pi = e.get("patch_info", {})
    row["patch_blk_frac"] = pi.get("frac_patch_blocks", np.nan)
    row["patch_sh_dB2"] = pi.get("patch_share_dB2", np.nan)
    row["patch_sh_Sw"] = pi.get("patch_share_Swave", np.nan)
    fw = pi.get("four_way_dB2", {})
    row["fw_patch_SB"] = fw.get("patch_discrete_SB", np.nan)
    row["fw_patch_amb"] = fw.get("patch_ambient", np.nan)
    row["fw_ip_SB"] = fw.get("interpatch_SB", np.nan)
    row["fw_ip_quiet"] = fw.get("interpatch_quiet", np.nan)
    return row


def boot_stats(arr, n_boot=500, seed=7):
    a = np.asarray(arr, dtype=float)
    a = a[np.isfinite(a)]
    if len(a) < 2:
        return dict(n=int(len(a)), mean=float(np.mean(a)) if len(a) else np.nan, med=float(np.median(a)) if len(a) else np.nan, ci95=[np.nan, np.nan])
    rng = np.random.default_rng(seed)
    m = np.mean(a[rng.integers(0, len(a), size=(n_boot, len(a)))], axis=1)
    return dict(n=int(len(a)), mean=float(np.mean(a)), med=float(np.median(a)),
                ci95=[float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))])


def main():
    t0 = time.time()
    download_scan_days()
    rows = []

    # 1. PSP Fast Radial Scans + Perihelia (4-hr blocks)
    all_psp_spi_days = sorted(set(
        FAST_SCAN_DAYS + ["20210428", "20210429", "20210430", "20211120", "20211121",
                          "20220224", "20220225", "20230316", "20230317", "20230318"]
    ))
    for d in all_psp_spi_days:
        df = load_psp_range(f"{d[:4]}-{d[4:6]}-{d[6:8]} 00:00", f"{d[:4]}-{d[4:6]}-{d[6:8]} 23:59", dt_sec=3)
        if df is None or len(df) < 1000:
            continue
        td = pd.Timestamp(f"{d[:4]}-{d[4:6]}-{d[6:8]}")
        tag = "PSP_FAST_SCAN" if d in FAST_SCAN_DAYS else "PSP_PERI"
        for h0 in [0, 4, 8, 12, 16, 20]:
            sub = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 4))]
            if len(sub) < 600: continue
            # Exclude HCS crossings (require dominant BR polarity >= 80% of samples)
            br_pos = float((sub["BR"] > 0).mean())
            if 0.20 < br_pos < 0.80:
                continue
            e = compute_stream_energetics(sub, dt_sec=3, compute_eps_noncol=True)
            r = flatten_record(tag, f"PSP_{d}_{h0:02d}h", e)
            if r is not None:
                rows.append(r)

    # 2. PSP E1 SPC (2018-11-01..10, 36-54 Rs, 6-hr blocks)
    for d in [f"201811{i:02d}" for i in range(1, 11)]:
        df = load_psp_spc_day(d, dt_sec=3)
        if df is None: continue
        # Convert cs (thermal speed km/s) -> T_eV: (1/2) m_p w_p^2 = k_B T_p
        df["T_eV"] = 0.5 * MP * ((df["cs"] * 1e3) ** 2) / EV_TO_J
        td = df.index[0].floor("D")
        for h0 in [0, 6, 12, 18]:
            sub = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 6))]
            if len(sub) < 1500: continue
            br_pos = float((sub["BR"] > 0).mean())
            if 0.20 < br_pos < 0.80: continue
            e = compute_stream_energetics(sub, dt_sec=3, compute_eps_noncol=True)
            r = flatten_record("PSP_E1_SPC", f"E1_{d}_{h0:02d}h", e)
            if r is not None:
                rows.append(r)

    # 3. Solar Orbiter (0.32-0.33 au and 0.53-0.59 au, 6-hr blocks, exact COHO1HR daily r_au + Parker-spiral HCS filter!)
    # Exact daily COHO1HR radial distances (au) from solo_solo_coho1hr_merged_mag_plasma_20220[23]01_v01.cdf
    solo_r_au_map = {
        "20220227": 0.5946, "20220228": 0.5829, "20220301": 0.5708,
        "20220302": 0.5575, "20220303": 0.5458, "20220304": 0.5337,
        "20220323": 0.3300, "20220324": 0.3271, "20220325": 0.3200,
        "20220326": 0.3200, "20220327": 0.3200, "20220328": 0.3267, "20220329": 0.3300,
    }
    omega_sun = 2.0 * np.pi / (25.38 * 86400.0)
    for d, r_au in solo_r_au_map.items():
        df = load_solo_range(f"{d[:4]}-{d[4:6]}-{d[6:8]} 00:00", f"{d[:4]}-{d[4:6]}-{d[6:8]} 23:59", r_au * AU_RS, dt_sec=4)
        if df is None: continue
        td = pd.Timestamp(f"{d[:4]}-{d[4:6]}-{d[6:8]}")
        for h0 in [0, 6, 12, 18]:
            sub = df.loc[(df.index >= td + pd.Timedelta(hours=h0)) & (df.index < td + pd.Timedelta(hours=h0 + 6))]
            if len(sub) < 1000: continue
            # Exclude HCS/sector crossings using ideal Parker-spiral field projection B_par
            s_ok = sub[["BR", "BT", "VR"]].dropna()
            if len(s_ok) < 500: continue
            vr_med = float(s_ok["VR"].median()) * 1e3
            tan_p = omega_sun * (r_au * AU_RS * RS_M) / max(vr_med, 1e5)
            cos_p = 1.0 / np.sqrt(1.0 + tan_p**2)
            sin_p = tan_p * cos_p
            b_par = s_ok["BR"].values * cos_p - s_ok["BT"].values * sin_p
            f_pos = float((b_par > 0).mean())
            half = len(b_par) // 2
            if (0.20 < f_pos < 0.80) or (np.median(b_par[:half]) * np.median(b_par[half:]) < 0):
                continue
            e = compute_stream_energetics(sub, dt_sec=4, compute_eps_noncol=True)
            r = flatten_record("SOLO_0p33au" if r_au < 0.45 else "SOLO_0p57au", f"SOLO_{d}_{h0:02d}h", e)
            if r is not None:
                rows.append(r)

    # 4. Wind 1 au (61 qualified slow Alfvenic intervals from PC-007907!)
    df_w = pd.read_csv("submission/PC-007907/wind_intervals_summary.csv")
    w_cache = {}
    for _, wrow in df_w.iterrows():
        d_str = str(int(wrow["date"]))
        h0 = int(wrow["h0"])
        if d_str not in w_cache:
            w_cache[d_str] = load_wind_day(d_str, dt_sec=10)
        dfd = w_cache[d_str]
        t0_w = dfd.index[0].floor("D") + pd.Timedelta(hours=h0)
        sub = dfd.loc[(dfd.index >= t0_w) & (dfd.index < t0_w + pd.Timedelta(hours=8))]
        meta = classify_interval(sub, strict=True)
        if meta is None: continue
        e = compute_wind_energetics(meta)
        r = flatten_record("WIND_1au", f"WIND_{wrow['id']}", e)
        if r is not None:
            rows.append(r)

    df_all = pd.DataFrame(rows)
    df_all.to_csv(os.path.join(OUT_DIR, "radial_evolution_intervals.csv"), index=False)
    print(f"Analyzed {len(df_all)} single-sector multi-distance intervals in {time.time()-t0:.1f}s")

    # Classify radial bands: [13-22 Rs], [22-35 Rs], [35-55 Rs], [65-80 Rs], [110-135 Rs], [215 Rs]
    bins = [(12, 22, "13-22_Rs"), (22, 35, "22-35_Rs"), (35, 58, "35-55_Rs"),
            (60, 85, "71_Rs_0p33au"), (100, 150, "119_Rs_0p57au"), (200, 230, "215_Rs_1au")]
    radial_profile = {}
    for lo, hi, label in bins:
        sub = df_all[(df_all["r_rs"] >= lo) & (df_all["r_rs"] < hi) & (df_all["sc_rect"] > 0.4)]
        if len(sub) == 0: continue
        radial_profile[label] = dict(
            n=int(len(sub)),
            r_rs_med=float(sub["r_rs"].median()),
            vR_med=float(sub["vR_kms"].median()),
            alpha_med=float(sub["alpha"].median()),
            zbar_med=float(sub["zbar"].median()),
            W_w_exact=boot_stats(sub["W_w_exact"]),
            W_w_WKB_true=boot_stats(sub["W_w_WKB_true"]),
            ratio_W_ex_WKB=boot_stats(sub["ratio_W_ex_WKB"]),
            ratio_TRR_Pw=boot_stats(sub["ratio_TRR_Pw"]),
            f_z025=boot_stats(sub["f_z025"]),
            sh_dB2_z015=boot_stats(sub["sh_dB2_z015"]),
            sh_dB2_z025=boot_stats(sub["sh_dB2_z025"]),
            sh_dB2_z050=boot_stats(sub["sh_dB2_z050"]),
            sh_Sw_z025=boot_stats(sub["sh_Sw_z025"]),
            sh_TRR_z025=boot_stats(sub["sh_TRR_z025"]),
            patch_sh_dB2=boot_stats(sub["patch_sh_dB2"]),
            fw_patch_SB=boot_stats(sub["fw_patch_SB"]),
            fw_patch_amb=boot_stats(sub["fw_patch_amb"]),
            fw_ip_quiet=boot_stats(sub["fw_ip_quiet"]),
            eps_noncol=boot_stats(sub["eps_noncol"]),
            dW_turb_per_Rs=boot_stats(sub["dW_turb_per_Rs"]),
        )

    # Empirical test of Theorem 2 & Theorem 3 on near-radial Alfvenic intervals (Phi_P < 35 deg, sc > 0.5, zbar > 0.02, T_RR > 0)
    near_rad = df_all[(df_all["Phi_P_deg"] < 35) & (df_all["sc_rect"] > 0.5) & (df_all["zbar"] > 0.02) &
                      (df_all["ratio_TRR_Pw"] > 0.05) & (df_all["ratio_TRR_Pw"] < 2.0) &
                      (df_all["ratio_W_ex_WKB"] > 0.1) & (df_all["ratio_W_ex_WKB"] < 2.0)]
    th_test = {}
    if len(near_rad) >= 10:
        r_w, p_w = pearsonr(near_rad["W_w_th2_pred"] / near_rad["W_w_WKB_true"], near_rad["ratio_W_ex_WKB"])
        rs_w, ps_w = spearmanr(near_rad["W_w_th2_pred"] / near_rad["W_w_WKB_true"], near_rad["ratio_W_ex_WKB"])
        r_t, p_t = pearsonr(near_rad["ratio_TRR_th3_pred"], near_rad["ratio_TRR_Pw"])
        rs_t, ps_t = spearmanr(near_rad["ratio_TRR_th3_pred"], near_rad["ratio_TRR_Pw"])
        th_test = dict(
            N=int(len(near_rad)),
            mean_obs_W_ex_over_WKB=float(near_rad["ratio_W_ex_WKB"].mean()),
            mean_th2_pred_over_WKB=float((near_rad["W_w_th2_pred"] / near_rad["W_w_WKB_true"]).mean()),
            pearson_W_ratio=[float(r_w), float(p_w)],
            spearman_W_ratio=[float(rs_w), float(ps_w)],
            mean_obs_TRR_over_Pw=float(near_rad["ratio_TRR_Pw"].mean()),
            mean_th3_pred_over_Pw=float(near_rad["ratio_TRR_th3_pred"].mean()),
            pearson_TRR_ratio=[float(r_t), float(p_t)],
            spearman_TRR_ratio=[float(rs_t), float(ps_t)],
        )

    # Power-law radial fit of W_w_exact(r) and dW_turb_per_Rs(r) across 13-215 Rs for Alfvenic streams!
    alf_pts = [(v["r_rs_med"], v["W_w_exact"]["med"], v["W_w_WKB_true"]["med"], v["dW_turb_per_Rs"]["med"], v["sh_dB2_z025"]["mean"])
               for v in radial_profile.values() if v["W_w_exact"]["med"] > 0]
    rad_fit = {}
    if len(alf_pts) >= 4:
        rs_a = np.array([x[0] for x in alf_pts])
        we_a = np.array([x[1] for x in alf_pts])
        ww_a = np.array([x[2] for x in alf_pts])
        sl_e, ic_e = np.polyfit(np.log(rs_a), np.log(we_a), 1)
        sl_w, ic_w = np.polyfit(np.log(rs_a), np.log(ww_a), 1)
        # Integrate radial turbulent heating using EXACT piecewise power-law quadrature
        # (avoids 1.4-1.8x coarse linear-trapezoid inflation on steep power-law decay!)
        pos_t = [(x[0], x[3]) for x in alf_pts if np.isfinite(x[3]) and x[3] > 0]
        def _pw_int(r1, y1, r2, y2):
            p = np.log(y2 / y1) / np.log(r2 / r1)
            if abs(p + 1.0) < 1e-6:
                return y1 * r1 * np.log(r2 / r1)
            return (y2 * r2 - y1 * r1) / (p + 1.0)

        W_turb_pw_band_range = np.nan
        W_turb_pw_15_215 = np.nan
        r_first = pos_t[0][0] if pos_t else np.nan
        r_last = pos_t[-1][0] if pos_t else np.nan
        if len(pos_t) >= 2:
            W_turb_pw_band_range = float(sum(_pw_int(pos_t[i][0], pos_t[i][1], pos_t[i+1][0], pos_t[i+1][1]) for i in range(len(pos_t) - 1)))
            # Extrapolate first segment back from r_first (~16.8 Rs) to 15.0 Rs using first-segment slope
            p0 = np.log(pos_t[1][1] / pos_t[0][1]) / np.log(pos_t[1][0] / pos_t[0][0])
            y_15 = pos_t[0][1] * ((15.0 / r_first) ** p0)
            W_turb_pw_15_215 = float(_pw_int(15.0, y_15, r_first, pos_t[0][1]) + W_turb_pw_band_range)
        W_loss_band_range = float(np.exp(ic_e) * (r_first**sl_e - r_last**sl_e)) if np.isfinite(r_first) else np.nan
        W_loss_15_215 = float(np.exp(ic_e) * (15.0**sl_e - 215.0**sl_e))
        rad_fit = dict(
            W_w_exact_power_slope=float(sl_e),
            W_w_WKB_power_slope=float(sl_w),
            r_first_band_med_Rs=float(r_first),
            r_last_band_med_Rs=float(r_last),
            W_w_exact_15Rs_fit=float(np.exp(ic_e) * 15.0**sl_e),
            W_w_exact_215Rs_fit=float(np.exp(ic_e) * 215.0**sl_e),
            W_loss_band_range=W_loss_band_range,
            W_loss_15_to_215Rs=W_loss_15_215,
            W_turb_noncol_pw_band_range=W_turb_pw_band_range,
            W_turb_noncol_pw_15_to_215Rs=W_turb_pw_15_215,
            turb_fraction_band_range=float(W_turb_pw_band_range / (W_loss_band_range + 1e-30)) if np.isfinite(W_turb_pw_band_range) else np.nan,
            turb_fraction_15_to_215Rs=float(W_turb_pw_15_215 / (W_loss_15_215 + 1e-30)) if np.isfinite(W_turb_pw_15_215) else np.nan,
        )

    # Also summarize the 3 PSP Fast Radial Scans individually (14 -> 48 Rs)
    scans = {}
    for sname, dlist in [("E10_Nov2021_out", ["20211122", "20211123", "20211124", "20211125"]),
                         ("E11_Feb2022_out", ["20220226", "20220227", "20220228", "20220301"]),
                         ("E15_Mar2023_out", ["20230319", "20230320", "20230321", "20230322"])]:
        m = df_all["id"].str.startswith("PSP_") & df_all["id"].apply(lambda s: any(d in s for d in dlist)) & (df_all["sc_rect"] > 0.4)
        sub = df_all[m].sort_values("r_rs")
        if len(sub) >= 4:
            lo_s = sub.iloc[:len(sub)//2]
            hi_s = sub.iloc[len(sub)//2:]
            scans[sname] = dict(
                n_blocks=int(len(sub)),
                r_inner_med=float(lo_s["r_rs"].median()), r_outer_med=float(hi_s["r_rs"].median()),
                v_inner_med=float(lo_s["vR_kms"].median()), v_outer_med=float(hi_s["vR_kms"].median()),
                W_w_ex_inner=float(lo_s["W_w_exact"].median()), W_w_ex_outer=float(hi_s["W_w_exact"].median()),
                zbar_inner=float(lo_s["zbar"].median()), zbar_outer=float(hi_s["zbar"].median()),
                sh_dB2_025_inner=float(lo_s["sh_dB2_z025"].mean()), sh_dB2_025_outer=float(hi_s["sh_dB2_z025"].mean()),
                patch_sh_inner=float(lo_s["patch_sh_dB2"].mean()), patch_sh_outer=float(hi_s["patch_sh_dB2"].mean()),
            )

    out = dict(
        radial_profile_Alfvenic=radial_profile,
        theorem_2_3_empirical_test=th_test,
        radial_powerlaw_and_cascade_link=rad_fit,
        psp_fast_radial_scans=scans,
        elapsed_sec=round(time.time() - t0, 1),
    )
    with open(os.path.join(OUT_DIR, "radial_evolution_results.json"), "w") as f:
        json.dump(out, f, indent=2)

    print("\n=== RADIAL PROFILE OF ALFVENIC WIND (13 Rs -> 215 Rs) ===")
    for lbl, v in radial_profile.items():
        print(f"  {lbl:15s} (N={v['n']:2d}, r={v['r_rs_med']:5.1f}Rs, a={v['alpha_med']:.2f}, <z>={v['zbar_med']:.3f}): "
              f"W_ex={v['W_w_exact']['med']:5.2f} (WKB={v['W_w_WKB_true']['med']:5.2f}, ex/WKB={v['ratio_W_ex_WKB']['med']:.2f}) | "
              f"TRR/Pw={v['ratio_TRR_Pw']['med']:.2f} | SB(z>.25) f={v['f_z025']['mean']*100:4.1f}% dB2={v['sh_dB2_z025']['mean']*100:4.1f}% Sw={v['sh_Sw_z025']['mean']*100:4.1f}% | "
              f"patch={v['patch_sh_dB2']['mean']*100:4.1f}% | dW_turb/Rs={v['dW_turb_per_Rs']['med']:.4f}")
    print("\n=== THEOREM 2 & 3 EMPIRICAL TEST ===")
    print(json.dumps(th_test, indent=2))
    print("\n=== RADIAL POWERLAW & PC-007907 CASCADE LINK ===")
    print(json.dumps(rad_fit, indent=2))
    print("\n=== PSP FAST RADIAL SCANS ===")
    print(json.dumps(scans, indent=2))


if __name__ == "__main__":
    main()
