#!/usr/bin/env python3
"""
Multi-Encounter Parker Solar Probe (E1 SPC; E8, E10, E11, E15 SPAN-i) and
Solar Orbiter (0.32-0.60 au MAG + SWA-PAS) Exact-Law Switchback Energy Transfer
Analysis (PC-007907).

Computes across 13 Rs -> 0.60 au (bridging to Wind 1 au):
  - Isotropic PP98 (Hernandez et al. 2021 benchmark) vs cylindrical perpendicular PP98
    (true e_lperp normal vs l_hat, r <= 0.2 vs r = inf, global vs local B_l polarity).
  - Standard Taylor hypothesis l = -(V0 - V_sc)*tau vs Modified Taylor hypothesis
    l^out = -(V0 - V_sc + V_A_out)*tau, l^in = -(V0 - V_sc - V_A_out)*tau
    (crucial for low-M_A near-Sun PSP intervals).
  - Exact Theorem 2 collinear (residual-energy x edge-skewness) vs orthogonal
    (inward-wave coupling) decomposition of Y^out, Y^in, Y^tot.
  - Compressible Andres-Sahraoui (2017) exact-law flux F1 (density-weighted) and F2 (acoustic).
  - Pair-conditioned spatial decomposition (QQ quiet-quiet, BD boundary-crossing,
    SS inside-switchback) & Local Energy Transfer (LET) at MATCHED local theta_vB
    across z_c in {0.15, 0.25, 0.50}.
  - Wind-regime stratification (sub-Alfvenic/low-MA, fast, Alfvenic slow, non-Alfvenic slow),
    expanding-wind KHM ratio Pi_exp, cadence/duration/lag convergence tables,
    and 1000-resample interval bootstrap 95% CIs.
"""
import json
import os
import re
import time
import warnings
from concurrent.futures import ThreadPoolExecutor

import cdflib
import numpy as np
import pandas as pd
import requests

warnings.filterwarnings("ignore")

MU0 = 4.0e-7 * np.pi
MP = 1.67262192e-27
RS_KM = 695700.0
AU_KM = 1.495978707e8
CACHE_DIR = ".tmp/PC-007907/psp_solo"
OUT_DIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)

# Bad SPAN-i QUALITY_FLAG bits: Bit 0 (Overflow), Bit 3 (Spoiler), Bit 8 (Over-deflection),
# Bit 10 (Bad energy table), Bit 11 (MCP test)
SPI_BAD_MASK = (1 << 0) | (1 << 3) | (1 << 8) | (1 << 10) | (1 << 11)


def fetch_file(url, dest):
    if os.path.exists(dest) and os.path.getsize(dest) > 10000:
        return dest
    for _ in range(3):
        try:
            r = requests.get(url, timeout=45)
            if r.status_code == 200 and len(r.content) > 10000:
                with open(dest, "wb") as f:
                    f.write(r.content)
                return dest
        except Exception:
            time.sleep(1.0)
    return None


def get_spdf_map(base_url):
    r = requests.get(base_url, timeout=20)
    if r.status_code != 200:
        return {}
    files = re.findall(r'href="([^"]+_(\d{8})_v\d+\.cdf)"', r.text)
    fmap = {}
    for fn, dt in files:
        fmap[dt] = base_url + fn  # keeps highest version if sorted
    return fmap


def download_datasets():
    """Download PSP E1 (MAG+SPC), E8/E10/E11/E15 (MAG+SPAN-i), and SolO 2022 (MAG+PAS)."""
    psp_e1_dates = [f"201811{d:02d}" for d in range(1, 11)]
    psp_spi_sets = {
        "E8": ["20210428", "20210429", "20210430"],
        "E10": ["20211120", "20211121", "20211122", "20211123"],
        "E11": ["20220224", "20220225", "20220226", "20220227"],
        "E15": ["20230316", "20230317", "20230318", "20230319"],
    }
    solo_dates = (
        [f"202202{d:02d}" for d in [27, 28]]
        + [f"202203{d:02d}" for d in [1, 2, 3, 4]]
        + [f"202203{d:02d}" for d in range(23, 30)]
    )

    # Fetch directory listings
    mag_maps = {}
    spi_maps = {}
    for yr in ["2018", "2021", "2022", "2023"]:
        mag_maps.update(get_spdf_map(f"https://spdf.gsfc.nasa.gov/pub/data/psp/fields/l2/mag_rtn_4_per_cycle/{yr}/"))
    spc_map = get_spdf_map("https://spdf.gsfc.nasa.gov/pub/data/psp/sweap/spc/l3/l3i/2018/")
    for yr in ["2021", "2022", "2023"]:
        spi_maps.update(get_spdf_map(f"https://spdf.gsfc.nasa.gov/pub/data/psp/sweap/spi/l3/spi_sf00_l3_mom/{yr}/"))
    smag_map = get_spdf_map("https://spdf.gsfc.nasa.gov/pub/data/solar-orbiter/mag/science/l2/rtn-normal/2022/")
    spas_map = get_spdf_map("https://spdf.gsfc.nasa.gov/pub/data/solar-orbiter/swa/science/l2/pas-grnd-mom/2022/")

    tasks = []
    for d in psp_e1_dates:
        if d in mag_maps and d in spc_map:
            tasks.append((mag_maps[d], os.path.join(CACHE_DIR, f"psp_mag_{d}.cdf")))
            tasks.append((spc_map[d], os.path.join(CACHE_DIR, f"psp_spc_{d}.cdf")))
    for enc, dlist in psp_spi_sets.items():
        for d in dlist:
            if d in mag_maps and d in spi_maps:
                tasks.append((mag_maps[d], os.path.join(CACHE_DIR, f"psp_mag_{d}.cdf")))
                tasks.append((spi_maps[d], os.path.join(CACHE_DIR, f"psp_spi_{d}.cdf")))
    for d in solo_dates:
        if d in smag_map and d in spas_map:
            tasks.append((smag_map[d], os.path.join(CACHE_DIR, f"solo_mag_{d}.cdf")))
            tasks.append((spas_map[d], os.path.join(CACHE_DIR, f"solo_pas_{d}.cdf")))

    print(f"Downloading {len(tasks)} PSP/SolO CDF files (cached files skipped)...")
    with ThreadPoolExecutor(max_workers=2) as ex:
        list(ex.map(lambda a: fetch_file(a[0], a[1]), tasks))
    return psp_e1_dates, psp_spi_sets, solo_dates


def load_psp_spc_day(d_str, dt_sec=3):
    mag_p = os.path.join(CACHE_DIR, f"psp_mag_{d_str}.cdf")
    spc_p = os.path.join(CACHE_DIR, f"psp_spc_{d_str}.cdf")
    if not (os.path.exists(mag_p) and os.path.exists(spc_p)):
        return None
    try:
        cm = cdflib.CDF(mag_p)
        t_b = cdflib.cdfepoch.to_datetime(cm.varget("epoch_mag_RTN_4_Sa_per_Cyc"))
        B = cm.varget("psp_fld_l2_mag_RTN_4_Sa_per_Cyc").astype(np.float64)
        bad_b = ~np.isfinite(B).all(axis=1) | (np.abs(B) > 5000).any(axis=1)
        B[bad_b] = np.nan

        cs = cdflib.CDF(spc_p)
        t_p = cdflib.cdfepoch.to_datetime(cs.varget("Epoch"))
        V = cs.varget("vp_fit_RTN").astype(np.float64)
        n = cs.varget("np_fit").astype(np.float64)
        wp = cs.varget("wp_fit").astype(np.float64)  # km/s thermal speed sqrt(2 kB Tp / mp)
        gf = cs.varget("general_flag")
        pos = cs.varget("sc_pos_HCI").astype(np.float64)
        r_rs = np.linalg.norm(pos, axis=1) / RS_KM
        # Approximate PSP spacecraft velocity in RTN during E1 perihelion: Vr small, Vt ~ 95 km/s
        # Compute directly from sc_vel_HCI projected or keep Vr_sc=0, Vt_sc ~ 80-95 km/s
        sc_vel_hci = cs.varget("sc_vel_HCI").astype(np.float64)
        # Exact HCI -> RTN basis: R = pos/|pos|, T = normalize(Z_HCI x R), N = R x T
        r_mag = np.linalg.norm(pos, axis=1)
        r_hat = pos / (r_mag[:, None] + 1e-12)
        z_hci = np.array([0.0, 0.0, 1.0])
        t_raw = np.cross(z_hci, r_hat)
        t_hat = t_raw / (np.linalg.norm(t_raw, axis=1, keepdims=True) + 1e-12)
        n_hat = np.cross(r_hat, t_hat)
        vr_sc = np.sum(sc_vel_hci * r_hat, axis=1)
        vt_sc = np.sum(sc_vel_hci * t_hat, axis=1)
        vn_sc = np.sum(sc_vel_hci * n_hat, axis=1)

        bad_p = (gf != 0) | (n <= 1.0) | (n > 20000) | (V[:, 0] < 80) | (V[:, 0] > 1500) | ~np.isfinite(V).all(axis=1)
        bad_vsc = bad_p | ~np.isfinite(sc_vel_hci).all(axis=1) | (np.abs(sc_vel_hci) > 1e5).any(axis=1) | ~np.isfinite(pos).all(axis=1)
        V[bad_p] = np.nan
        n[bad_p] = np.nan
        wp[bad_p | (wp <= 5) | (wp > 500)] = np.nan
        vr_sc[bad_vsc] = np.nan
        vt_sc[bad_vsc] = np.nan
        vn_sc[bad_vsc] = np.nan

        df_b = pd.DataFrame(B, index=pd.DatetimeIndex(t_b), columns=["BR", "BT", "BN"]).resample(f"{dt_sec}s").mean()
        df_p = pd.DataFrame({
            "VR": V[:, 0], "VT": V[:, 1], "VN": V[:, 2], "n": n,
            "cs": wp, "r_rs": r_rs, "Vsc_R": vr_sc, "Vsc_T": vt_sc, "Vsc_N": vn_sc,
        }, index=pd.DatetimeIndex(t_p)).resample(f"{dt_sec}s").mean()
        return df_b.join(df_p, how="inner")
    except Exception:
        return None


def load_psp_spi_day(d_str, dt_sec=3):
    mag_p = os.path.join(CACHE_DIR, f"psp_mag_{d_str}.cdf")
    spi_p = os.path.join(CACHE_DIR, f"psp_spi_{d_str}.cdf")
    if not (os.path.exists(mag_p) and os.path.exists(spi_p)):
        return None
    try:
        cm = cdflib.CDF(mag_p)
        t_b = cdflib.cdfepoch.to_datetime(cm.varget("epoch_mag_RTN_4_Sa_per_Cyc"))
        B = cm.varget("psp_fld_l2_mag_RTN_4_Sa_per_Cyc").astype(np.float64)
        bad_b = ~np.isfinite(B).all(axis=1) | (np.abs(B) > 10000).any(axis=1)
        B[bad_b] = np.nan

        cp = cdflib.CDF(spi_p)
        t_p = cdflib.cdfepoch.to_datetime(cp.varget("Epoch"))
        V = cp.varget("VEL_RTN_SUN").astype(np.float64)
        Vsc = cp.varget("SC_VEL_RTN_SUN").astype(np.float64)
        n = cp.varget("DENS").astype(np.float64)
        T_eV = cp.varget("TEMP").astype(np.float64)
        r_rs = cp.varget("SUN_DIST").astype(np.float64) / RS_KM
        qf = cp.varget("QUALITY_FLAG")
        ef_phi = cp.varget("EFLUX_VS_PHI")
        pidx = np.argmax(np.nan_to_num(ef_phi, nan=-1.0), axis=1)

        bad_qf = (qf & SPI_BAD_MASK) != 0
        bad_fov = (pidx == 0) | (pidx == 7)  # exclude FOV-edge-clipped proton peaks
        bad_p = (bad_qf | bad_fov | (n <= 5.0) | (n > 50000) | (V[:, 0] < 80) | (V[:, 0] > 1500)
                 | ~np.isfinite(V).all(axis=1) | ~np.isfinite(n))
        V[bad_p] = np.nan
        Vsc[bad_p | (np.abs(Vsc) > 1e5).any(axis=1) | ~np.isfinite(Vsc).all(axis=1)] = np.nan
        n[bad_p] = np.nan
        T_eV[bad_p | (T_eV <= 1.0) | (T_eV > 5000.0)] = np.nan
        cs = np.sqrt(2.0 * T_eV * 1.60217663e-19 / MP) / 1e3  # km/s

        df_b = pd.DataFrame(B, index=pd.DatetimeIndex(t_b), columns=["BR", "BT", "BN"]).resample(f"{dt_sec}s").mean()
        df_p = pd.DataFrame({
            "VR": V[:, 0], "VT": V[:, 1], "VN": V[:, 2], "n": n, "cs": cs, "r_rs": r_rs,
            "Vsc_R": Vsc[:, 0], "Vsc_T": Vsc[:, 1], "Vsc_N": Vsc[:, 2],
        }, index=pd.DatetimeIndex(t_p)).resample(f"{dt_sec}s").mean()
        return df_b.join(df_p, how="inner")
    except Exception:
        return None


def load_solo_day(d_str, dt_sec=4):
    mag_p = os.path.join(CACHE_DIR, f"solo_mag_{d_str}.cdf")
    pas_p = os.path.join(CACHE_DIR, f"solo_pas_{d_str}.cdf")
    if not (os.path.exists(mag_p) and os.path.exists(pas_p)):
        return None
    try:
        cm = cdflib.CDF(mag_p)
        t_b = cdflib.cdfepoch.to_datetime(cm.varget("EPOCH"))
        B = cm.varget("B_RTN").astype(np.float64)
        qfb = cm.varget("QUALITY_FLAG")
        bad_b = (qfb < 2) | ~np.isfinite(B).all(axis=1) | (np.abs(B) > 2000).any(axis=1)
        B[bad_b] = np.nan

        cp = cdflib.CDF(pas_p)
        t_p = cdflib.cdfepoch.to_datetime(cp.varget("Epoch"))
        V = cp.varget("V_RTN").astype(np.float64)
        Vsc = cp.varget("V_SOLO_RTN").astype(np.float64)
        n = cp.varget("N").astype(np.float64)
        T_eV = cp.varget("T").astype(np.float64)
        qfp = cp.varget("quality_factor")
        bad_p = (qfp > 0.25) | (n <= 0.2) | (n > 2000) | (V[:, 0] < 150) | (V[:, 0] > 1200) | ~np.isfinite(V).all(axis=1)
        V[bad_p] = np.nan
        Vsc[bad_p | (np.abs(Vsc) > 1e5).any(axis=1) | ~np.isfinite(Vsc).all(axis=1)] = np.nan
        n[bad_p] = np.nan
        T_eV[bad_p | (T_eV <= 0.5) | (T_eV > 2000)] = np.nan
        cs = np.sqrt(2.0 * T_eV * 1.60217663e-19 / MP) / 1e3

        # Approximate SolO radial distance from date (Feb 27-Mar 4 2022 ~ 0.59-0.52 au; Mar 23-29 2022 ~ 0.33 au)
        m_i = int(d_str[4:6])
        d_i = int(d_str[6:8])
        if m_i == 2:
            r_au = 0.59 - 0.01 * (d_i - 27)
        elif d_i <= 6:
            r_au = 0.57 - 0.012 * d_i
        else:
            r_au = 0.325 + 0.002 * abs(d_i - 26)
        r_rs = np.full(len(t_p), r_au * AU_KM / RS_KM)

        df_b = pd.DataFrame(B, index=pd.DatetimeIndex(t_b), columns=["BR", "BT", "BN"]).resample(f"{dt_sec}s").mean()
        df_p = pd.DataFrame({
            "VR": V[:, 0], "VT": V[:, 1], "VN": V[:, 2], "n": n, "cs": cs, "r_rs": r_rs,
            "Vsc_R": Vsc[:, 0], "Vsc_T": Vsc[:, 1], "Vsc_N": Vsc[:, 2],
        }, index=pd.DatetimeIndex(t_p)).resample(f"{dt_sec}s").mean()
        return df_b.join(df_p, how="inner")
    except Exception:
        return None


def analyze_rtn_interval(df_int, dt_sec, mission_tag, int_id, lags_sec, z_crits=(0.15, 0.25, 0.50)):
    """
    Comprehensive 3rd-order exact-law, compressible AS17, LET, and matched-theta_vB
    analysis on one RTN solar-wind interval (PSP or Solar Orbiter).
    """
    cols = ["BR", "BT", "BN", "VR", "VT", "VN", "n"]
    good_frac = float(df_int[cols].notna().all(axis=1).mean())
    if good_frac < 0.75:
        return None, None
    d = df_int.interpolate(method="linear", limit=4).dropna(subset=cols)
    if len(d) < 0.75 * len(df_int) or len(d) < 300:
        return None, None

    B = d[["BR", "BT", "BN"]].values
    V = d[["VR", "VT", "VN"]].values
    Vsc = d[["Vsc_R", "Vsc_T", "Vsc_N"]].fillna(0.0).values
    n = d["n"].values
    cs_med = float(d["cs"].median()) if d["cs"].notna().any() else 40.0
    r_rs = float(d["r_rs"].median())
    r_au = r_rs * RS_KM / AU_KM

    Vmag = np.linalg.norm(V, axis=1)
    V0_vec = np.mean(V, axis=0)
    Vsc0_vec = np.mean(Vsc, axis=0)
    Vrel_vec = V0_vec - Vsc0_vec  # plasma flow relative to spacecraft in RTN
    Vrel_mag = float(np.linalg.norm(Vrel_vec))
    V0 = float(np.mean(Vmag))
    Bmag = np.linalg.norm(B, axis=1)
    B0_mag = float(np.mean(Bmag))
    B0_vec = np.mean(B, axis=0)
    n0 = float(np.mean(n))

    Cn = float(np.mean((n - n0)**2) / n0**2)
    CB = float(np.mean((Bmag - B0_mag)**2) / B0_mag**2)
    CV = float(np.mean((Vmag - V0)**2) / V0**2)

    conv = 1e-9 / np.sqrt(MU0 * MP * n0 * 1e6) / 1e3
    b_incomp = B * conv
    vA_loc = B * 1e-9 / np.sqrt(MU0 * MP * n[:, None] * 1e6) / 1e3
    VA0 = float(B0_mag * conv)
    MA = V0 / (VA0 + 1e-12)
    beta_p = float((cs_med / (VA0 + 1e-12))**2)  # since cs^2 = 2 kB Tp / mp, beta_p = 2 mu0 n kB Tp / B^2 = cs^2 / VA^2

    dV0 = V - V0_vec
    db0 = b_incomp - np.mean(b_incomp, axis=0)
    Ep = float(np.mean(np.sum((dV0 + db0)**2, axis=1)))
    Em = float(np.mean(np.sum((dV0 - db0)**2, axis=1)))
    Ev = float(np.mean(np.sum(dV0**2, axis=1)))
    Eb = float(np.mean(np.sum(db0**2, axis=1)))
    # In RTN, +R points outward from Sun!
    # Outward Alfven wave has dv = -db if B0_R > 0 (sc_raw < 0), dv = +db if B0_R < 0 (sc_raw > 0)
    sc_raw = (Ep - Em) / (Ep + Em + 1e-30)
    sr = (Ev - Eb) / (Ev + Eb + 1e-30)
    # Global sector polarity using dominant B_R (or cross-helicity consistency)
    # Use sign of median(BR) as robust sector polarity against occasional reversals (avoid HCS if |B0_vec|/B0_mag < 0.3)
    B_unit_mean = B0_vec / (np.linalg.norm(B0_vec) + 1e-12)
    # Check if interval is dominated by one magnetic sector (no HCS crossing):
    # Deflection z = 0.5*(1 - cos(theta_{B, B_bg})) using mode/Parker background direction!
    # Compute robust background direction B_bg from component medians (less biased by switchbacks than mean!)
    B_med = np.median(B, axis=0)
    B_bg_hat = B_med / (np.linalg.norm(B_med) + 1e-12)
    # Global sector polarity: outward sector (B_bg_R > 0) => sigma_out = -1; inward sector (B_bg_R < 0) => sigma_out = +1
    sigma_out_g = -1.0 if B_bg_hat[0] > 0 else +1.0
    # Rectified cross-helicity (positive = anti-sunward / outward dominant!)
    sc_rect = sigma_out_g * sc_raw
    alpha_eff = float(sigma_out_g * np.mean(np.sum(dV0 * db0, axis=1)) / (Eb + 1e-30))

    cos_th_bg = np.clip((B @ B_bg_hat) / (Bmag + 1e-12), -1.0, 1.0)
    z_arr = 0.5 * (1.0 - cos_th_bg)
    z_mean = float(np.mean(z_arr))
    z_frac_015 = float(np.mean(z_arr > 0.15))
    z_frac_025 = float(np.mean(z_arr > 0.25))
    z_frac_050 = float(np.mean(z_arr > 0.50))

    # Local field-to-flow sampling angle theta_vB relative to spacecraft-frame flow Vrel_vec
    l_hat_TH = -Vrel_vec / (Vrel_mag + 1e-12)
    # Modified Taylor hypothesis velocities (Bourouaine & Perez 2019):
    # Outward fluctuations propagate at V_out = V0 + V_A_out (where V_A_out = (-sigma_out_g)*VA0*B_bg_hat points anti-sunward!)
    V_A_out_vec = (-sigma_out_g) * VA0 * B_bg_hat
    Veff_out = Vrel_vec + V_A_out_vec
    Veff_in = Vrel_vec - V_A_out_vec
    Veff_out_mag = float(np.linalg.norm(Veff_out))
    Veff_in_mag = float(np.linalg.norm(Veff_in))
    l_hat_MTH_out = -Veff_out / (Veff_out_mag + 1e-12)
    l_hat_MTH_in = -Veff_in / (Veff_in_mag + 1e-12)

    th_vB_arr = np.degrees(np.arccos(np.clip(np.abs((B @ (-l_hat_TH)) / (Bmag + 1e-12)), 0.0, 1.0)))

    # Regime classification
    if MA < 1.8:
        regime = "sub_or_trans_Alfvenic"
    elif V0 >= 450.0 and sc_rect > 0.4:
        regime = "fast_Alfvenic"
    elif sc_rect > 0.5:
        regime = "slow_Alfvenic"
    else:
        regime = "slow_nonAlfvenic"

    rho_rel = n / n0
    e_int = (cs_med**2) * np.log(rho_rel)
    rhoV = rho_rel[:, None] * V
    rhovA = rho_rel[:, None] * vA_loc

    # Structure functions across inertial lags
    th_edges = np.array([0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 90.1])
    lag_rows = []
    # Pair stats for each z_crit (also store per-lag stats for equal-lag pair-fraction-weighted shares!)
    def _empty_bucket():
        return {"sum_Y": 0.0, "sum_Y_iso": 0.0, "sum_Y_col": 0.0, "sum_Y_orth": 0.0,
                "sum_F1": 0.0, "sum_F2": 0.0, "sum_lp": 0.0, "sum_l": 0.0, "cnt": 0,
                "th_Y": np.zeros(6), "th_Y_iso": np.zeros(6), "th_Y_col": np.zeros(6), "th_Y_orth": np.zeros(6),
                "th_lp": np.zeros(6), "th_l": np.zeros(6), "th_cnt": np.zeros(6)}

    pair_stats = {
        zc: {mk: _empty_bucket() for mk in ["QQ", "BD", "SS", "ALL"]}
        for zc in z_crits
    }
    pair_stats["by_lag"] = {}

    for tau in lags_sec:
        step = int(round(tau / dt_sec))
        if step <= 0 or step >= len(B) // 3:
            continue
        ell_TH = -Vrel_vec * tau
        ell_mag = Vrel_mag * tau
        ell_MTH_out_mag = Veff_out_mag * tau
        ell_MTH_in_mag = Veff_in_mag * tau

        dV = V[step:] - V[:-step]
        db = b_incomp[step:] - b_incomp[:-step]
        B_mid = 0.5 * (B[step:] + B[:-step])
        B_mid_mag = np.linalg.norm(B_mid, axis=1)
        vb = B_mid_mag > 1e-6
        if vb.mean() < 0.5:
            continue
        e_B = np.zeros_like(B_mid)
        e_B[vb] = B_mid[vb] / B_mid_mag[vb, None]

        dzp = dV + db
        dzm = dV - db
        if sigma_out_g > 0:
            dz_out_g, dz_in_g = dzp, dzm
        else:
            dz_out_g, dz_in_g = dzm, dzp

        # Local B_mid polarity (in RTN: B_mid_R > 0 => outward => z_out = z^-, B_mid_R < 0 => inward => z_out = z^+)
        loc_inw = B_mid[:, 0] < 0
        dz_out_loc = np.where(loc_inw[:, None], dzp, dzm)
        dz_in_loc = np.where(loc_inw[:, None], dzm, dzp)

        Y_out_g = dz_in_g * np.sum(dz_out_g**2, axis=1)[:, None]
        Y_in_g = dz_out_g * np.sum(dz_in_g**2, axis=1)[:, None]
        Y_tot_v = 0.5 * (Y_out_g + Y_in_g)
        Y_out_loc = dz_in_loc * np.sum(dz_out_loc**2, axis=1)[:, None]
        Y_in_loc = dz_out_loc * np.sum(dz_in_loc**2, axis=1)[:, None]

        # Theorem 2 collinear vs orthogonal split
        db_sq = np.sum(db**2, axis=1)
        c_in = np.sum(dz_in_g * db, axis=1) / (db_sq + 1e-30)
        c_out = np.sum(dz_out_g * db, axis=1) / (db_sq + 1e-30)
        Y_out_col = (c_in[:, None] * db) * np.sum(dz_out_g**2, axis=1)[:, None]
        Y_out_orth = Y_out_g - Y_out_col
        Y_in_col = (c_out[:, None] * db) * np.sum(dz_in_g**2, axis=1)[:, None]
        Y_in_orth = Y_in_g - Y_in_col
        Y_tot_col = 0.5 * (Y_out_col + Y_in_col)
        Y_tot_orth = 0.5 * (Y_out_orth + Y_in_orth)

        # Signed magnetic skewness (positive for steep leading edge in BOTH sectors!)
        skew_b = float(np.mean((-sigma_out_g) * (db @ l_hat_TH) * db_sq))
        Ev_t = float(np.mean(np.sum(dV**2, axis=1)))
        Eb_t = float(np.mean(db_sq))
        alpha_t = float(sigma_out_g * np.mean(np.sum(dV * db, axis=1)) / (Eb_t + 1e-30))
        sr_t = (Ev_t - Eb_t) / (Ev_t + Eb_t + 1e-30)

        # Compressible AS17 flux F1, F2
        dvA = vA_loc[step:] - vA_loc[:-step]
        drhoV = rhoV[step:] - rhoV[:-step]
        drhovA = rhovA[step:] - rhovA[:-step]
        F1_v = (
            (np.sum(drhoV * dV, axis=1) + np.sum(drhovA * dvA, axis=1))[:, None] * dV
            - (np.sum(drhoV * dvA, axis=1) + np.sum(dV * drhovA, axis=1))[:, None] * dvA
        )
        F2_v = (2.0 * (e_int[step:] - e_int[:-step]) * (rho_rel[step:] - rho_rel[:-step]))[:, None] * dV

        # Cylindrical geometry around B_mid
        l_par = e_B @ ell_TH
        l_perp_vec = ell_TH[None, :] - l_par[:, None] * e_B
        l_perp_mag = np.linalg.norm(l_perp_vec, axis=1)
        sin_th = np.clip(l_perp_mag / (ell_mag + 1e-30), 0.0, 1.0)
        th_loc = np.degrees(np.arcsin(sin_th))
        vlp = vb & (l_perp_mag > 1e-3 * ell_mag)
        e_lperp = np.zeros_like(l_perp_vec)
        e_lperp[vlp] = l_perp_vec[vlp] / l_perp_mag[vlp, None]

        # Perpendicular magnetic skewness along e_lperp (matches cylindrical projection of Y_res!)
        db_perp = db - np.sum(db * e_B, axis=1)[:, None] * e_B
        skew_b_perp = float(np.mean((-sigma_out_g) * np.sum(db_perp[vlp] * e_lperp[vlp], axis=1) * db_sq[vlp])) if vlp.any() else np.nan

        # Transverse parts
        def perp_proj(vec):
            vp = vec - np.sum(vec * e_B, axis=1)[:, None] * e_B
            return np.sum(vp * e_lperp, axis=1), vp @ l_hat_TH

        Y_tot_ce, Y_tot_cl = perp_proj(Y_tot_v)
        Y_out_ce, _ = perp_proj(Y_out_g)
        Y_in_ce, _ = perp_proj(Y_in_g)
        Y_out_loc_ce, _ = perp_proj(Y_out_loc)
        Y_in_loc_ce, _ = perp_proj(Y_in_loc)
        Y_col_ce, _ = perp_proj(Y_tot_col)
        Y_orth_ce, _ = perp_proj(Y_tot_orth)
        F1_ce, _ = perp_proj(F1_v)
        F2_ce, _ = perp_proj(F2_v)

        # Modified Taylor Hypothesis perpendicular scales & projections
        ell_MTH_out_vec = -Veff_out * tau
        ell_MTH_in_vec = -Veff_in * tau
        lp_mth_out_v = ell_MTH_out_vec[None, :] - (e_B @ ell_MTH_out_vec)[:, None] * e_B
        lp_mth_out_m = np.linalg.norm(lp_mth_out_v, axis=1)
        lp_mth_in_v = ell_MTH_in_vec[None, :] - (e_B @ ell_MTH_in_vec)[:, None] * e_B
        lp_mth_in_m = np.linalg.norm(lp_mth_in_v, axis=1)
        e_lp_mo = np.divide(lp_mth_out_v, lp_mth_out_m[:, None], out=np.zeros_like(lp_mth_out_v), where=lp_mth_out_m[:, None] > 1e-3 * ell_MTH_out_mag)
        e_lp_mi = np.divide(lp_mth_in_v, lp_mth_in_m[:, None], out=np.zeros_like(lp_mth_in_v), where=lp_mth_in_m[:, None] > 1e-3 * ell_MTH_in_mag)
        Y_out_mth = np.sum((Y_out_g - np.sum(Y_out_g * e_B, axis=1)[:, None] * e_B) * e_lp_mo, axis=1)
        Y_in_mth = np.sum((Y_in_g - np.sum(Y_in_g * e_B, axis=1)[:, None] * e_B) * e_lp_mi, axis=1)

        # Bourouaine r(t, tau)
        dz_o_p = np.sum(dz_out_loc * e_B, axis=1)
        dz_o_perp = np.linalg.norm(dz_out_loc - dz_o_p[:, None] * e_B, axis=1)
        dz_i_p = np.sum(dz_in_loc * e_B, axis=1)
        dz_i_perp = np.linalg.norm(dz_in_loc - dz_i_p[:, None] * e_B, axis=1)
        r_max = np.maximum(np.abs(dz_o_p) / (dz_o_perp + 1e-12), np.abs(dz_i_p) / (dz_i_perp + 1e-12))

        m_inf = vlp
        m_02 = vlp & (r_max <= 0.2)
        lp_m_inf = float(np.mean(l_perp_mag[m_inf])) if m_inf.any() else np.nan
        lp_m_02 = float(np.mean(l_perp_mag[m_02])) if np.sum(m_02) >= 20 else np.nan

        Y_tot_L = Y_tot_v @ l_hat_TH
        eps_iso = float(-0.75 * np.mean(Y_tot_L) / ell_mag * 1e6)
        sin2_m = float(np.mean(sin_th**2))

        eps_mth_out = float(-0.5 * np.mean(Y_out_mth[vb]) / (np.mean(lp_mth_out_m[vb]) + 1e-30) * 1e6) if np.mean(lp_mth_out_m[vb]) > 0 else np.nan
        eps_mth_in = float(-0.5 * np.mean(Y_in_mth[vb]) / (np.mean(lp_mth_in_m[vb]) + 1e-30) * 1e6) if np.mean(lp_mth_in_m[vb]) > 0 else np.nan
        eps_mth_tot = 0.5 * (eps_mth_out + eps_mth_in)

        # Expanding-wind KHM proxy H_exp ~ (V0 / r) * (Ev + Eb)/2 * 1e6 [J/kg/s]
        H_exp = float((V0 / (r_rs * RS_KM)) * 0.5 * (Ev_t + Eb_t) * 1e6)

        lrow = dict(
            tau=float(tau), ell_km=float(ell_mag), l_perp_km=lp_m_inf,
            sin2_th_vB=sin2_m, alpha_t=alpha_t, sr_t=sr_t, skew_b=skew_b, skew_b_perp=skew_b_perp, H_exp=H_exp,
            eps_iso=eps_iso,
            eps_iso_geom_corr=float(eps_iso / (1.5 * sin2_m + 1e-12)),
            eps_cyl_e_rinf=float(-0.5 * np.mean(Y_tot_ce[m_inf]) / lp_m_inf * 1e6) if np.isfinite(lp_m_inf) else np.nan,
            eps_cyl_l_rinf=float(-0.5 * np.mean(Y_tot_cl[m_inf]) / lp_m_inf * 1e6) if np.isfinite(lp_m_inf) else np.nan,
            eps_cyl_e_r0p2=float(-0.5 * np.mean(Y_tot_ce[m_02]) / lp_m_02 * 1e6) if np.isfinite(lp_m_02) else np.nan,
            eps_cyl_l_r0p2=float(-0.5 * np.mean(Y_tot_cl[m_02]) / lp_m_02 * 1e6) if np.isfinite(lp_m_02) else np.nan,
            eps_out_g_rinf=float(-0.5 * np.mean(Y_out_ce[m_inf]) / lp_m_inf * 1e6) if np.isfinite(lp_m_inf) else np.nan,
            eps_in_g_rinf=float(-0.5 * np.mean(Y_in_ce[m_inf]) / lp_m_inf * 1e6) if np.isfinite(lp_m_inf) else np.nan,
            eps_out_g_r0p2=float(-0.5 * np.mean(Y_out_ce[m_02]) / lp_m_02 * 1e6) if np.isfinite(lp_m_02) else np.nan,
            eps_in_g_r0p2=float(-0.5 * np.mean(Y_in_ce[m_02]) / lp_m_02 * 1e6) if np.isfinite(lp_m_02) else np.nan,
            eps_out_loc_r0p2=float(-0.5 * np.mean(Y_out_loc_ce[m_02]) / lp_m_02 * 1e6) if np.isfinite(lp_m_02) else np.nan,
            eps_in_loc_r0p2=float(-0.5 * np.mean(Y_in_loc_ce[m_02]) / lp_m_02 * 1e6) if np.isfinite(lp_m_02) else np.nan,
            eps_col_rinf=float(-0.5 * np.mean(Y_col_ce[m_inf]) / lp_m_inf * 1e6) if np.isfinite(lp_m_inf) else np.nan,
            eps_orth_rinf=float(-0.5 * np.mean(Y_orth_ce[m_inf]) / lp_m_inf * 1e6) if np.isfinite(lp_m_inf) else np.nan,
            eps_col_r0p2=float(-0.5 * np.mean(Y_col_ce[m_02]) / lp_m_02 * 1e6) if np.isfinite(lp_m_02) else np.nan,
            eps_orth_r0p2=float(-0.5 * np.mean(Y_orth_ce[m_02]) / lp_m_02 * 1e6) if np.isfinite(lp_m_02) else np.nan,
            eps_F1_rinf=float(-0.5 * np.mean(F1_ce[m_inf]) / lp_m_inf * 1e6) if np.isfinite(lp_m_inf) else np.nan,
            eps_F2_rinf=float(-0.5 * np.mean(F2_ce[m_inf]) / lp_m_inf * 1e6) if np.isfinite(lp_m_inf) else np.nan,
            eps_MTH_tot=eps_mth_tot,
            eps_MTH_out=eps_mth_out,
            eps_MTH_in=eps_mth_in,
            frac_r0p2=float(np.mean(m_02)),
            frac_loc_rev=float(np.mean(loc_inw != (sigma_out_g > 0))),
        )
        lag_rows.append(lrow)

        # Pair-conditioned spatial decomposition across inertial range (both pooled & per-lag)
        th_bin = np.clip(np.digitize(th_loc, th_edges) - 1, 0, 5)
        tau_key = int(tau)
        pair_stats["by_lag"][tau_key] = {zc: {mk: _empty_bucket() for mk in ["QQ", "BD", "SS", "ALL"]} for zc in z_crits}
        for zc in z_crits:
            s1 = z_arr[:-step] > zc
            s2 = z_arr[step:] > zc
            for mk, m in [("QQ", vlp & (~s1) & (~s2)), ("BD", vlp & (s1 ^ s2)), ("SS", vlp & s1 & s2), ("ALL", vlp)]:
                if not np.any(m):
                    continue
                for st in (pair_stats[zc][mk], pair_stats["by_lag"][tau_key][zc][mk]):
                    st["sum_Y"] += float(np.sum(Y_tot_ce[m]))
                    st["sum_Y_iso"] += float(np.sum(Y_tot_L[m]))
                    st["sum_Y_col"] += float(np.sum(Y_col_ce[m]))
                    st["sum_Y_orth"] += float(np.sum(Y_orth_ce[m]))
                    st["sum_F1"] += float(np.sum(F1_ce[m]))
                    st["sum_F2"] += float(np.sum(F2_ce[m]))
                    st["sum_lp"] += float(np.sum(l_perp_mag[m]))
                    st["sum_l"] += float(ell_mag * np.sum(m))
                    st["cnt"] += int(np.sum(m))
                    for bi in range(6):
                        mb = m & (th_bin == bi)
                        if np.any(mb):
                            st["th_Y"][bi] += float(np.sum(Y_tot_ce[mb]))
                            st["th_Y_iso"][bi] += float(np.sum(Y_tot_L[mb]))
                            st["th_Y_col"][bi] += float(np.sum(Y_col_ce[mb]))
                            st["th_Y_orth"][bi] += float(np.sum(Y_orth_ce[mb]))
                            st["th_lp"][bi] += float(np.sum(l_perp_mag[mb]))
                            st["th_l"][bi] += float(ell_mag * np.sum(mb))
                            st["th_cnt"][bi] += int(np.sum(mb))

    if not lag_rows:
        return None, None
    df_l = pd.DataFrame(lag_rows)
    # Summary averaged over the inertial lags passed in
    meta_out = dict(
        id=int_id, mission=mission_tag, regime=regime, r_rs=r_rs, r_au=r_au,
        V0=V0, Vrel=Vrel_mag, n0=n0, B0=B0_mag, VA0=VA0, MA=MA, beta_p=beta_p,
        Cn=Cn, CB=CB, CV=CV, sc_rect=sc_rect, sr=sr, alpha=alpha_eff,
        z_mean=z_mean, z_frac_015=z_frac_015, z_frac_025=z_frac_025, z_frac_050=z_frac_050,
        th_vB_mean=float(np.mean(th_vB_arr)), good_frac=good_frac,
    )
    for col in df_l.columns:
        if col not in ("tau", "ell_km", "l_perp_km"):
            meta_out[col] = float(df_l[col].mean())
    return meta_out, pair_stats


def boot_ci(vals, n_boot=1000, seed=42):
    a = np.asarray(vals, dtype=float)
    a = a[np.isfinite(a)]
    if len(a) < 2:
        return dict(n=int(len(a)), mean=float(np.mean(a)) if len(a) else np.nan, se=np.nan, ci95=[np.nan, np.nan])
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(a), size=(n_boot, len(a)))
    m = np.mean(a[idx], axis=1)
    return dict(n=int(len(a)), mean=float(np.mean(a)), se=float(np.std(m)),
                ci95=[float(np.percentile(m, 2.5)), float(np.percentile(m, 97.5))])


def agg_pair_stats(p_list, zc=0.25):
    tot = {mk: {"sum_Y": 0.0, "sum_Y_iso": 0.0, "sum_Y_col": 0.0, "sum_Y_orth": 0.0,
                "sum_F1": 0.0, "sum_F2": 0.0, "sum_lp": 0.0, "sum_l": 0.0, "cnt": 0,
                "th_Y": np.zeros(6), "th_Y_iso": np.zeros(6), "th_Y_col": np.zeros(6), "th_Y_orth": np.zeros(6),
                "th_lp": np.zeros(6), "th_l": np.zeros(6), "th_cnt": np.zeros(6)} for mk in ["QQ", "BD", "SS", "ALL"]}
    for ps in p_list:
        for mk in ["QQ", "BD", "SS", "ALL"]:
            s = ps[zc][mk]
            d = tot[mk]
            for f in ["sum_Y", "sum_Y_iso", "sum_Y_col", "sum_Y_orth", "sum_F1", "sum_F2", "sum_lp", "sum_l", "cnt"]:
                d[f] += s[f]
            for f in ["th_Y", "th_Y_iso", "th_Y_col", "th_Y_orth", "th_lp", "th_l", "th_cnt"]:
                d[f] += s[f]
    out = {}
    ref_w = tot["QQ"]["th_cnt"].astype(float)
    ref_w = ref_w / max(ref_w.sum(), 1.0)
    for mk, d in tot.items():
        lp = d["sum_lp"]
        ll = d["sum_l"]
        th_eps_cyl = [float(-0.5 * d["th_Y"][i] / d["th_lp"][i] * 1e6) if d["th_lp"][i] > 0 else np.nan for i in range(6)]
        th_eps_iso = [float(-0.75 * d["th_Y_iso"][i] / d["th_l"][i] * 1e6) if d["th_l"][i] > 0 else np.nan for i in range(6)]
        th_eps_col = [float(-0.5 * d["th_Y_col"][i] / d["th_lp"][i] * 1e6) if d["th_lp"][i] > 0 else np.nan for i in range(6)]
        th_eps_orth = [float(-0.5 * d["th_Y_orth"][i] / d["th_lp"][i] * 1e6) if d["th_lp"][i] > 0 else np.nan for i in range(6)]
        ok = np.isfinite(th_eps_cyl) & (d["th_cnt"] >= 50)
        matched_cyl = float(np.sum(ref_w[ok] * np.array(th_eps_cyl)[ok]) / np.sum(ref_w[ok])) if ok.any() else np.nan
        matched_iso = float(np.sum(ref_w[ok] * np.array(th_eps_iso)[ok]) / np.sum(ref_w[ok])) if ok.any() else np.nan
        matched_col = float(np.sum(ref_w[ok] * np.array(th_eps_col)[ok]) / np.sum(ref_w[ok])) if ok.any() else np.nan
        matched_orth = float(np.sum(ref_w[ok] * np.array(th_eps_orth)[ok]) / np.sum(ref_w[ok])) if ok.any() else np.nan
        out[mk] = dict(
            cnt=int(d["cnt"]),
            frac=float(d["cnt"] / max(tot["ALL"]["cnt"], 1)),
            eps_cyl=float(-0.5 * d["sum_Y"] / lp * 1e6) if lp > 0 else np.nan,
            eps_iso=float(-0.75 * d["sum_Y_iso"] / ll * 1e6) if ll > 0 else np.nan,
            eps_col=float(-0.5 * d["sum_Y_col"] / lp * 1e6) if lp > 0 else np.nan,
            eps_orth=float(-0.5 * d["sum_Y_orth"] / lp * 1e6) if lp > 0 else np.nan,
            eps_F1=float(-0.5 * d["sum_F1"] / lp * 1e6) if lp > 0 else np.nan,
            eps_F2=float(-0.5 * d["sum_F2"] / lp * 1e6) if lp > 0 else np.nan,
            eps_cyl_matched_thvB=matched_cyl,
            eps_iso_matched_thvB=matched_iso,
            eps_col_matched_thvB=matched_col,
            eps_orth_matched_thvB=matched_orth,
            th_eps_cyl=th_eps_cyl,
            th_eps_orth=th_eps_orth,
            th_eps_iso=th_eps_iso,
            th_cnt=d["th_cnt"].astype(int).tolist(),
        )
    return out


def main():
    t0 = time.time()
    psp_e1_dates, psp_spi_sets, solo_dates = download_datasets()
    print(f"Downloads complete in {time.time()-t0:.1f}s")

    # Inertial-range lag grids (spacecraft-appropriate inertial range, well above Nyquist & below outer scale):
    # PSP E1 (~36-54 Rs): 18s - 600s (Hernandez 2021 inertial range ~ 10s - 1000s)
    # PSP E8/E10/E11/E15 (~13-25 Rs): 12s - 360s
    # SolO (0.32-0.60 au): 40s - 1200s
    lags_e1 = [18, 30, 51, 90, 150, 270, 450, 600]
    lags_peri = [12, 21, 36, 60, 105, 180, 300]
    lags_solo = [40, 80, 140, 240, 420, 720, 1200]

    all_metas = []
    pair_by_group = {}

    def record_interval(groups, meta, ps):
        all_metas.append(meta)
        for grp in groups:
            pair_by_group.setdefault(grp, []).append(ps)

    # 1. PSP E1 (6-hr windows matching Hernandez et al. 2021)
    for d_str in psp_e1_dates:
        df = load_psp_spc_day(d_str, dt_sec=3)
        if df is None: continue
        t_day = df.index[0].floor("D")
        for h0 in [0, 6, 12, 18]:
            sub = df.loc[(df.index >= t_day + pd.Timedelta(hours=h0)) & (df.index < t_day + pd.Timedelta(hours=h0 + 6))]
            m, ps = analyze_rtn_interval(sub, 3, "PSP_E1_SPC", f"E1_{d_str}_{h0:02d}h", lags_e1)
            if m is not None:
                record_interval(["PSP_E1_SPC", f"REGIME_{m['regime']}"], m, ps)

    # 2. PSP E8, E10, E11, E15 (4-hr windows)
    for enc, dlist in psp_spi_sets.items():
        for d_str in dlist:
            df = load_psp_spi_day(d_str, dt_sec=3)
            if df is None: continue
            t_day = df.index[0].floor("D")
            for h0 in [0, 4, 8, 12, 16, 20]:
                sub = df.loc[(df.index >= t_day + pd.Timedelta(hours=h0)) & (df.index < t_day + pd.Timedelta(hours=h0 + 4))]
                m, ps = analyze_rtn_interval(sub, 3, f"PSP_{enc}_SPI", f"{enc}_{d_str}_{h0:02d}h", lags_peri)
                if m is not None:
                    grps = ["PSP_PERI_SPI", f"PSP_{enc}_SPI", f"REGIME_{m['regime']}"]
                    if m["MA"] >= 1.8 and m["Cn"] < 0.25:
                        grps.append("PSP_PERI_SUPER_ALF")
                    elif m["MA"] < 1.8:
                        grps.append("PSP_PERI_SUB_ALF")
                    record_interval(grps, m, ps)

    # 3. Solar Orbiter (6-hr windows, split by 0.33 au vs 0.57 au)
    for d_str in solo_dates:
        df = load_solo_day(d_str, dt_sec=4)
        if df is None: continue
        t_day = df.index[0].floor("D")
        for h0 in [0, 6, 12, 18]:
            sub = df.loc[(df.index >= t_day + pd.Timedelta(hours=h0)) & (df.index < t_day + pd.Timedelta(hours=h0 + 6))]
            m, ps = analyze_rtn_interval(sub, 4, "SOLO_2022", f"SOLO_{d_str}_{h0:02d}h", lags_solo)
            if m is not None:
                band = "SOLO_0p33au" if m["r_au"] < 0.45 else "SOLO_0p57au"
                record_interval(["SOLO_ALL", band, f"REGIME_{m['regime']}"], m, ps)

    df_all = pd.DataFrame(all_metas)
    df_all.to_csv(os.path.join(OUT_DIR, "psp_solo_intervals_summary.csv"), index=False)
    print(f"Analyzed {len(df_all)} PSP+SolO intervals in {time.time()-t0:.1f}s")
    print(df_all.groupby("mission")[["r_rs", "V0", "MA", "z_mean", "sc_rect", "sr", "eps_iso", "eps_cyl_e_rinf", "eps_cyl_e_r0p2"]].mean())

    # Correlations on PSP E1 (Hernandez et al. 2021 direct test: isotropic vs cylindrical!)
    from scipy.stats import spearmanr
    e1 = df_all[df_all["mission"] == "PSP_E1_SPC"]
    hernandez_test = {}
    if len(e1) >= 6:
        for col in ["eps_iso", "eps_iso_geom_corr", "eps_cyl_e_rinf", "eps_cyl_e_r0p2", "eps_orth_rinf", "eps_col_rinf", "eps_F1_rinf"]:
            r_abs, p_abs = spearmanr(e1["z_mean"], np.abs(e1[col]), nan_policy="omit")
            r_sgn, p_sgn = spearmanr(e1["z_mean"], e1[col], nan_policy="omit")
            pos_m = e1[col] > 0
            r_pos, p_pos = spearmanr(e1.loc[pos_m, "z_mean"], e1.loc[pos_m, col]) if pos_m.sum() >= 5 else (np.nan, np.nan)
            hernandez_test[col] = dict(
                n=int(len(e1)), n_pos=int(pos_m.sum()), n_neg=int((e1[col] < 0).sum()),
                spearman_abs_vs_z=[float(r_abs), float(p_abs)],
                spearman_signed_vs_z=[float(r_sgn), float(p_sgn)],
                spearman_pos_only_vs_z=[float(r_pos), float(p_pos)],
            )
        r_th, p_th = spearmanr(e1["z_mean"], e1["sin2_th_vB"])
        hernandez_test["spearman_sin2_th_vB_vs_z"] = [float(r_th), float(p_th)]

    # Group summaries with bootstrap CIs & spatial pair decompositions (for z_c = 0.15, 0.25, 0.50)
    summary_groups = {}
    key_cols = [
        "r_rs", "r_au", "V0", "MA", "beta_p", "sc_rect", "sr", "alpha", "z_mean", "th_vB_mean", "sin2_th_vB",
        "eps_iso", "eps_iso_geom_corr", "eps_cyl_e_rinf", "eps_cyl_l_rinf", "eps_cyl_e_r0p2", "eps_cyl_l_r0p2",
        "eps_out_g_rinf", "eps_in_g_rinf", "eps_out_g_r0p2", "eps_in_g_r0p2",
        "eps_out_loc_r0p2", "eps_in_loc_r0p2", "eps_col_rinf", "eps_orth_rinf", "eps_col_r0p2", "eps_orth_r0p2",
        "eps_F1_rinf", "eps_F2_rinf", "eps_MTH_tot", "eps_MTH_out", "eps_MTH_in",
        "skew_b", "skew_b_perp", "H_exp", "frac_r0p2", "frac_loc_rev",
    ]
    group_filters = {
        "PSP_E1_SPC": df_all["mission"] == "PSP_E1_SPC",
        "PSP_PERI_SPI": df_all["mission"].str.startswith("PSP_E") & (df_all["mission"] != "PSP_E1_SPC"),
        "PSP_PERI_SUPER_ALF": df_all["mission"].str.startswith("PSP_E") & (df_all["mission"] != "PSP_E1_SPC") & (df_all["MA"] >= 1.8) & (df_all["Cn"] < 0.25),
        "PSP_PERI_SUB_ALF": df_all["mission"].str.startswith("PSP_E") & (df_all["mission"] != "PSP_E1_SPC") & (df_all["MA"] < 1.8),
        "SOLO_0p33au": (df_all["mission"] == "SOLO_2022") & (df_all["r_au"] < 0.45),
        "SOLO_0p57au": (df_all["mission"] == "SOLO_2022") & (df_all["r_au"] >= 0.45),
        "SOLO_ALL": df_all["mission"] == "SOLO_2022",
        "REGIME_sub_or_trans_Alfvenic": df_all["regime"] == "sub_or_trans_Alfvenic",
        "REGIME_fast_Alfvenic": df_all["regime"] == "fast_Alfvenic",
        "REGIME_slow_Alfvenic": df_all["regime"] == "slow_Alfvenic",
        "REGIME_slow_nonAlfvenic": df_all["regime"] == "slow_nonAlfvenic",
        "PSP_PERI_highSB": (df_all["mission"].str.startswith("PSP_E") & (df_all["mission"] != "PSP_E1_SPC") & (df_all["z_mean"] > 0.12)),
        "PSP_PERI_lowSB": (df_all["mission"].str.startswith("PSP_E") & (df_all["mission"] != "PSP_E1_SPC") & (df_all["z_mean"] <= 0.08)),
        "PSP_E1_highSB": (df_all["mission"] == "PSP_E1_SPC") & (df_all["z_mean"] > 0.10),
        "PSP_E1_lowSB": (df_all["mission"] == "PSP_E1_SPC") & (df_all["z_mean"] <= 0.06),
    }
    for gname, mask in group_filters.items():
        sub = df_all[mask]
        gdict = {"n_intervals": int(len(sub))}
        for c in key_cols:
            gdict[c] = boot_ci(sub[c].values)
        # Signed & positive fractions
        gdict["frac_pos_cyl_rinf"] = float((sub["eps_cyl_e_rinf"] > 0).mean()) if len(sub) else np.nan
        gdict["frac_pos_cyl_r0p2"] = float((sub["eps_cyl_e_r0p2"] > 0).mean()) if len(sub) else np.nan
        gdict["frac_pos_iso"] = float((sub["eps_iso"] > 0).mean()) if len(sub) else np.nan
        summary_groups[gname] = gdict

    pair_results = {}
    for gname in ["PSP_E1_SPC", "PSP_PERI_SPI", "PSP_PERI_SUPER_ALF", "PSP_PERI_SUB_ALF", "SOLO_0p33au", "SOLO_0p57au", "SOLO_ALL",
                  "REGIME_sub_or_trans_Alfvenic", "REGIME_fast_Alfvenic", "REGIME_slow_Alfvenic", "REGIME_slow_nonAlfvenic"]:
        if gname in pair_by_group:
            pair_results[gname] = {f"zc_{zc:.2f}": agg_pair_stats(pair_by_group[gname], zc=zc) for zc in (0.15, 0.25, 0.50)}

    # Lag-range convergence check on PSP E1 (2018-11-01..10): short inertial [18-90s] vs full [18-600s] vs long [90-600s]
    conv_checks = {}
    for lag_tag, lag_set in [("short_18_90s", [18, 30, 51, 90]), ("full_18_600s", [18, 30, 51, 90, 150, 270, 450, 600]), ("long_90_600s", [90, 150, 270, 450, 600])]:
        rows_l = []
        for d_str in psp_e1_dates:
            df_d = load_psp_spc_day(d_str, dt_sec=3)
            if df_d is None: continue
            t_d = df_d.index[0].floor("D")
            for h0 in [0, 6, 12, 18]:
                sub = df_d.loc[(df_d.index >= t_d + pd.Timedelta(hours=h0)) & (df_d.index < t_d + pd.Timedelta(hours=h0 + 6))]
                m, _ = analyze_rtn_interval(sub, 3, "lag_conv", f"lc_{d_str}_{h0}", lag_set)
                if m is not None:
                    rows_l.append(m)
        if rows_l:
            dfl = pd.DataFrame(rows_l)
            conv_checks[f"PSP_E1_lag_{lag_tag}"] = {
                "n": len(dfl),
                **{k: float(dfl[k].mean()) for k in ["eps_iso", "eps_cyl_e_rinf", "eps_col_rinf", "eps_orth_rinf", "eps_F1_rinf"]},
                **{f"{k}_med": float(dfl[k].median()) for k in ["eps_iso", "eps_cyl_e_rinf", "eps_col_rinf", "eps_orth_rinf"]},
            }

    # Cadence convergence on PSP E1 (2018-11-01..05: 1s vs 3s vs 10s, restricted to identical common intervals!)
    cad_dfs = {}
    for dt_c in [1, 3, 10]:
        rows_c = []
        for d_str in psp_e1_dates[:5]:
            df_d = load_psp_spc_day(d_str, dt_sec=dt_c)
            if df_d is None: continue
            t_d = df_d.index[0].floor("D")
            for h0 in [0, 6, 12, 18]:
                sub = df_d.loc[(df_d.index >= t_d + pd.Timedelta(hours=h0)) & (df_d.index < t_d + pd.Timedelta(hours=h0 + 6))]
                m, _ = analyze_rtn_interval(sub, dt_c, "cad_conv", f"cc_{d_str}_{h0}", [20, 40, 80, 160, 320, 600])
                if m is not None:
                    rows_c.append(m)
        if rows_c:
            cad_dfs[dt_c] = pd.DataFrame(rows_c)
    if len(cad_dfs) == 3:
        common_ids = set(cad_dfs[1]["id"]) & set(cad_dfs[3]["id"]) & set(cad_dfs[10]["id"])
        for dt_c in [1, 3, 10]:
            dfc = cad_dfs[dt_c][cad_dfs[dt_c]["id"].isin(common_ids)]
            conv_checks[f"PSP_E1_dt{dt_c}s"] = {
                "n": len(dfc),
                **{k: float(dfc[k].mean()) for k in ["eps_iso", "eps_cyl_e_rinf", "eps_col_rinf", "eps_orth_rinf", "eps_F1_rinf"]},
                "eps_orth_rinf_med": float(dfc["eps_orth_rinf"].median()),
            }

    # Duration convergence on PSP E1 (3h vs 6h vs 12h on 2018-11-01..05)
    for dur in [3, 6, 12]:
        rows_d = []
        for d_str in psp_e1_dates[:5]:
            df_d = load_psp_spc_day(d_str, dt_sec=3)
            if df_d is None: continue
            t_d = df_d.index[0].floor("D")
            for h0 in range(0, 24, dur):
                sub = df_d.loc[(df_d.index >= t_d + pd.Timedelta(hours=h0)) & (df_d.index < t_d + pd.Timedelta(hours=h0 + dur))]
                m, _ = analyze_rtn_interval(sub, 3, "dur_conv", f"dc_{d_str}_{h0}", [18, 30, 51, 90, 150, 270, 450, 600])
                if m is not None:
                    rows_d.append(m)
        if rows_d:
            dfd = pd.DataFrame(rows_d)
            conv_checks[f"PSP_E1_dur{dur}h"] = {
                "n": len(dfd),
                **{k: float(dfd[k].mean()) for k in ["eps_iso", "eps_cyl_e_rinf", "eps_col_rinf", "eps_orth_rinf", "eps_F1_rinf"]},
                "eps_orth_rinf_med": float(dfd["eps_orth_rinf"].median()),
            }

    out = dict(
        hernandez_E1_test=hernandez_test,
        summary_groups=summary_groups,
        spatial_pair_decomp=pair_results,
        convergence_checks=conv_checks,
        elapsed_sec=round(time.time() - t0, 1),
    )
    with open(os.path.join(OUT_DIR, "psp_solo_results.json"), "w") as f:
        json.dump(out, f, indent=2)

    print(f"\nDONE PSP+SolO in {out['elapsed_sec']}s!")
    print("\n=== Hernandez E1 Correlation Test (z_mean vs eps) ===")
    print(json.dumps(hernandez_test, indent=2))
    print("\n=== Spatial Pair Decomposition (zc = 0.25, units J kg^-1 s^-1) ===")
    for gname in ["PSP_E1_SPC", "PSP_PERI_SPI", "SOLO_0p33au", "SOLO_0p57au"]:
        if gname in pair_results:
            print(f"--- {gname} ---")
            for mk in ["QQ", "BD", "SS", "ALL"]:
                v = pair_results[gname]["zc_0.25"][mk]
                print(f"  {mk:3s} (frac={v['frac']:.3f}): cyl={v['eps_cyl']:+10.1f}, cyl_thMatch={v['eps_cyl_matched_thvB']:+10.1f}, "
                      f"iso={v['eps_iso']:+10.1f}, iso_thMatch={v['eps_iso_matched_thvB']:+10.1f}, "
                      f"col={v['eps_col']:+10.1f}, orth={v['eps_orth']:+10.1f}, F1={v['eps_F1']:+10.1f}, F2={v['eps_F2']:+9.1f}")
    print("\n=== Convergence checks ===")
    print(json.dumps(conv_checks, indent=2))


if __name__ == "__main__":
    main()
