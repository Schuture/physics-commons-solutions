#!/usr/bin/env python3
"""
Multi-Conjunction PSP-Solar Orbiter Switchback Energy & Momentum Flux Budget (PC-004218).

Analyzes 9 HCS-free windows across 7 polarity-matched PSP-SolO radial/ballistic
conjunctions (2021-2024) spanning fast, Alfvenic-slow, and slow solar wind, including
the Rivera et al. (2024 Science, 2025 ApJ) Feb 2022 E11 benchmark conjunctions:
  - Ep1_2021Aug_Slow (2021-08-11..15): Slow wind (30.2 -> 146.2 Rs, clean)
  - Ep2_2021Nov_Fast (2021-11-19..22): Fast wind (23.1 -> 206.4 Rs, non-clean f_M/f_B=0.28)
  - Ep3a_2022Feb_Fast_Rivera24 (2022-02-25..27): Rivera+2024 Fast benchmark (13.3 -> 127.7 Rs, clean)
  - Ep3b_2022Feb_BroadPatch_HCSfree (2022-02-25..27): 8h single-sector patch context (13.3 -> 127.7 Rs, clean)
  - Ep3c_2022Feb_Slow_Rivera25 (2022-02-25..28): Rivera+2025 slow benchmark (13.4 -> 125.0 Rs, clean)
  - Ep4_2022Jun_Fast (2022-05-31..06-03): Fast wind (25.1 -> 202.1 Rs, clean)
  - Ep5_2022Sep_PostCME_SlowAlf (2022-09-06..08): Post-CME slow Alfvenic (13.3 -> 146.2 Rs, non-clean f_M/f_B=0.27)
  - Ep7_2023Mar_Fast_HCSfree (2023-03-17..19): Perihelion fast wind (13.6 -> 114.0 Rs, clean)
  - Ep10_2024Apr_SlowAlf (2024-03-31..04-02): Inner-heliosphere slow Alfvenic wind (25.1 -> 64.5 Rs, clean)

For every conjunction window, computes:
  1. Exact finite-amplitude MHD wave energy flux W_w^exact vs true WKB W_w^WKB vs Rivera text formula.
  2. Exact radial Maxwell + Reynolds wave stress T_RR^wave & spherical anisotropy A_sph vs P_w^WKB (Theorem 3 test).
  3. Conditional decomposition into discrete switchbacks (z > z_c, sweeping z_c in {0.10, 0.15, 0.25, 0.50}),
     switchback patches (10-min <z> > 0.10) vs inter-patch quiet wind, and ambient Alfvenic fluctuations (z <= z_c).
  4. Mechanical acceleration work (exact vs WKB) vs dissipative heating vs observed proton non-adiabatic heating,
     and direct comparison to radially integrated PC-007907 non-collinear turbulent cascade rate eps_noncol.
  5. Cadence (1s/3s/10s), background-field (median/mean/parker), and detrending (1h/4h/12h) convergence + 5-min block-bootstrap 95% CIs.
"""
import socket
import urllib3.util.connection
urllib3.util.connection.allowed_gai_family = lambda: socket.AF_INET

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
EV_TO_J = 1.602176634e-19
KB = 1.380649e-23
G_MSUN = 1.3271244e20  # m^3 s^-2
RS_M = 6.957e8         # m
RS_KM = 695700.0
AU_M = 1.495978707e11
AU_RS = AU_M / RS_M
SPI_BAD_MASK = (1 << 0) | (1 << 3) | (1 << 8) | (1 << 10) | (1 << 11)

CACHE_DIR = ".tmp/PC-004218/cdfs"
ALT_CACHE = ".tmp/PC-007907/psp_solo"
OUT_DIR = "submission/PC-004218"
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)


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
            time.sleep(0.8)
    return None


def get_spdf_map(base_url):
    r = requests.get(base_url, timeout=20)
    if r.status_code != 200:
        return {}
    fmap = {}
    for fn, dt in re.findall(r'href="([^"]+_(\d{8})_v\d+\.cdf)"', r.text):
        fmap[dt] = base_url + fn
    return fmap


def find_cached(fname):
    for d in [CACHE_DIR, ALT_CACHE]:
        p = os.path.join(d, fname)
        if os.path.exists(p) and os.path.getsize(p) > 10000:
            return p
    return None


CONJUNCTIONS = [
    dict(
        id="Ep1_2021Aug_Slow",
        type_hint="slow",
        psp_start="2021-08-11 21:00", psp_end="2021-08-12 07:00",
        solo_start="2021-08-15 03:00", solo_end="2021-08-15 15:00",
        r_solo_rs=0.680 * AU_RS,
    ),
    dict(
        id="Ep2_2021Nov_Fast",
        type_hint="fast",
        psp_start="2021-11-19 15:00", psp_end="2021-11-20 03:00",
        solo_start="2021-11-22 00:00", solo_end="2021-11-22 14:00",
        r_solo_rs=0.960 * AU_RS,
    ),
    dict(
        id="Ep3a_2022Feb_Fast_Rivera24",
        type_hint="fast_benchmark",
        # Exact Rivera et al. (2024 Science) window: PSP Feb 25 15:00-16:40, SolO Feb 27 09:00-17:00
        psp_start="2022-02-25 15:00", psp_end="2022-02-25 16:40",
        solo_start="2022-02-27 09:00", solo_end="2022-02-27 17:00",
        r_solo_rs=127.7,
    ),
    dict(
        id="Ep3b_2022Feb_BroadPatch_HCSfree",
        type_hint="fast_plus_patch",
        # Strictly single-sector (BR_pos=100%) 8-hr patch+inter-patch context around Rivera+24
        psp_start="2022-02-25 14:00", psp_end="2022-02-25 22:00",
        solo_start="2022-02-27 06:00", solo_end="2022-02-27 20:00",
        r_solo_rs=127.7,
    ),
    dict(
        id="Ep3c_2022Feb_Slow_Rivera25",
        type_hint="slow_nonAlfvenic_benchmark",
        # Exact Rivera et al. (2025 ApJ) slow non-Alfvenic stream: PSP Feb 25 12:50-13:30, SolO Feb 28 13:30-16:00
        psp_start="2022-02-25 12:50", psp_end="2022-02-25 13:30",
        solo_start="2022-02-28 13:30", solo_end="2022-02-28 16:00",
        r_solo_rs=125.0,
    ),
    dict(
        id="Ep4_2022Jun_Fast",
        type_hint="fast",
        psp_start="2022-05-31 00:00", psp_end="2022-05-31 12:00",
        solo_start="2022-06-02 18:00", solo_end="2022-06-03 08:00",
        r_solo_rs=0.940 * AU_RS,
    ),
    dict(
        id="Ep5_2022Sep_PostCME_SlowAlf",
        type_hint="slow_alfvenic",
        # Post-CME single-sector interval (excluding 00-02 UT 706 km/s CME sheath!)
        psp_start="2022-09-06 02:30", psp_end="2022-09-06 08:00",
        solo_start="2022-09-08 02:00", solo_end="2022-09-08 12:00",
        r_solo_rs=0.680 * AU_RS,
    ),
    dict(
        id="Ep7_2023Mar_Fast_HCSfree",
        type_hint="fast",
        # Strictly single-sector (BR_pos=100%, excluding pre-22:00 UT HCS crossing!)
        psp_start="2023-03-17 22:00", psp_end="2023-03-18 06:00",
        solo_start="2023-03-19 04:00", solo_end="2023-03-19 16:00",
        r_solo_rs=0.530 * AU_RS,
    ),
    dict(
        id="Ep10_2024Apr_SlowAlf",
        type_hint="slow_alfvenic",
        psp_start="2024-03-31 10:00", psp_end="2024-04-01 04:00",
        solo_start="2024-04-01 22:00", solo_end="2024-04-02 12:00",
        r_solo_rs=0.300 * AU_RS,
    ),
]


def download_conjunction_files():
    psp_dates = set()
    solo_dates = set()
    for c in CONJUNCTIONS:
        for t in pd.date_range(pd.Timestamp(c["psp_start"]).floor("D"), pd.Timestamp(c["psp_end"]).floor("D"), freq="D"):
            psp_dates.add(t.strftime("%Y%m%d"))
        for t in pd.date_range(pd.Timestamp(c["solo_start"]).floor("D"), pd.Timestamp(c["solo_end"]).floor("D"), freq="D"):
            solo_dates.add(t.strftime("%Y%m%d"))

    mag_m, spi_m, smag_m, spas_m = {}, {}, {}, {}
    for yr in sorted({d[:4] for d in psp_dates | solo_dates}):
        mag_m.update(get_spdf_map(f"https://spdf.gsfc.nasa.gov/pub/data/psp/fields/l2/mag_rtn_4_per_cycle/{yr}/"))
        spi_m.update(get_spdf_map(f"https://spdf.gsfc.nasa.gov/pub/data/psp/sweap/spi/l3/spi_sf00_l3_mom/{yr}/"))
        smag_m.update(get_spdf_map(f"https://spdf.gsfc.nasa.gov/pub/data/solar-orbiter/mag/science/l2/rtn-normal/{yr}/"))
        spas_m.update(get_spdf_map(f"https://spdf.gsfc.nasa.gov/pub/data/solar-orbiter/swa/science/l2/pas-grnd-mom/{yr}/"))

    tasks = []
    for d in sorted(psp_dates):
        for prefix, fmap in [("psp_mag", mag_m), ("psp_spi", spi_m)]:
            fn = f"{prefix}_{d}.cdf"
            if d in fmap and find_cached(fn) is None:
                tasks.append((fmap[d], os.path.join(CACHE_DIR, fn)))
    for d in sorted(solo_dates):
        for prefix, fmap in [("solo_mag", smag_m), ("solo_pas", spas_m)]:
            fn = f"{prefix}_{d}.cdf"
            if d in fmap and find_cached(fn) is None:
                tasks.append((fmap[d], os.path.join(CACHE_DIR, fn)))

    print(f"Downloading {len(tasks)} new conjunction CDF files (cached skipped)...")
    with ThreadPoolExecutor(max_workers=2) as ex:
        list(ex.map(lambda a: fetch_file(a[0], a[1]), tasks))


def load_psp_range(t0_str, t1_str, dt_sec=3):
    t0, t1 = pd.Timestamp(t0_str), pd.Timestamp(t1_str)
    dfs = []
    for day in pd.date_range(t0.floor("D"), t1.floor("D"), freq="D"):
        ds = day.strftime("%Y%m%d")
        mp = find_cached(f"psp_mag_{ds}.cdf")
        sp = find_cached(f"psp_spi_{ds}.cdf")
        if not (mp and sp):
            continue
        cm = cdflib.CDF(mp)
        tb = cdflib.cdfepoch.to_datetime(cm.varget("epoch_mag_RTN_4_Sa_per_Cyc"))
        B = cm.varget("psp_fld_l2_mag_RTN_4_Sa_per_Cyc").astype(np.float64)
        B[~np.isfinite(B).all(axis=1) | (np.abs(B) > 10000).any(axis=1)] = np.nan

        cp = cdflib.CDF(sp)
        tp = cdflib.cdfepoch.to_datetime(cp.varget("Epoch"))
        V = cp.varget("VEL_RTN_SUN").astype(np.float64)
        Vsc = cp.varget("SC_VEL_RTN_SUN").astype(np.float64)
        n = cp.varget("DENS").astype(np.float64)
        T_eV = cp.varget("TEMP").astype(np.float64)
        r_rs = cp.varget("SUN_DIST").astype(np.float64) / RS_KM
        qf = cp.varget("QUALITY_FLAG")
        ef = cp.varget("EFLUX_VS_PHI")
        pidx = np.argmax(np.nan_to_num(ef, nan=-1.0), axis=1)
        bad = ((qf & SPI_BAD_MASK) != 0) | (pidx == 0) | (pidx == 7) | (n <= 5) | (n > 5e4) | (V[:, 0] < 80) | (V[:, 0] > 1500) | ~np.isfinite(V).all(axis=1)
        V[bad] = np.nan
        Vsc[bad | (np.abs(Vsc) > 1e5).any(axis=1) | ~np.isfinite(Vsc).all(axis=1)] = np.nan
        n[bad] = np.nan
        T_eV[bad | (T_eV <= 1) | (T_eV > 5000)] = np.nan

        dfb = pd.DataFrame(B, index=pd.DatetimeIndex(tb), columns=["BR", "BT", "BN"]).resample(f"{dt_sec}s").mean()
        dfp = pd.DataFrame({
            "VR": V[:, 0], "VT": V[:, 1], "VN": V[:, 2], "n": n, "T_eV": T_eV, "r_rs": r_rs,
            "Vsc_R": Vsc[:, 0], "Vsc_T": Vsc[:, 1], "Vsc_N": Vsc[:, 2],
        }, index=pd.DatetimeIndex(tp)).resample(f"{dt_sec}s").mean()
        dfs.append(dfb.join(dfp, how="inner"))
    if not dfs:
        return None
    df = pd.concat(dfs).sort_index()
    return df.loc[(df.index >= t0) & (df.index <= t1)]


def load_solo_range(t0_str, t1_str, r_solo_rs, dt_sec=4):
    t0, t1 = pd.Timestamp(t0_str), pd.Timestamp(t1_str)
    dfs = []
    for day in pd.date_range(t0.floor("D"), t1.floor("D"), freq="D"):
        ds = day.strftime("%Y%m%d")
        mp = find_cached(f"solo_mag_{ds}.cdf")
        pp = find_cached(f"solo_pas_{ds}.cdf")
        if not (mp and pp):
            continue
        cm = cdflib.CDF(mp)
        tb = cdflib.cdfepoch.to_datetime(cm.varget("EPOCH"))
        B = cm.varget("B_RTN").astype(np.float64)
        qfb = cm.varget("QUALITY_FLAG")
        B[(qfb < 2) | ~np.isfinite(B).all(axis=1) | (np.abs(B) > 2000).any(axis=1)] = np.nan

        cp = cdflib.CDF(pp)
        tp = cdflib.cdfepoch.to_datetime(cp.varget("Epoch"))
        V = cp.varget("V_RTN").astype(np.float64)
        Vsc = cp.varget("V_SOLO_RTN").astype(np.float64)
        n = cp.varget("N").astype(np.float64)
        T_eV = cp.varget("T").astype(np.float64)
        qfp = cp.varget("quality_factor")
        bad = (qfp > 0.25) | (n <= 0.2) | (n > 2000) | (V[:, 0] < 150) | (V[:, 0] > 1200) | ~np.isfinite(V).all(axis=1)
        V[bad] = np.nan
        Vsc[bad | (np.abs(Vsc) > 1e5).any(axis=1) | ~np.isfinite(Vsc).all(axis=1)] = np.nan
        n[bad] = np.nan
        T_eV[bad | (T_eV <= 0.5) | (T_eV > 2000)] = np.nan

        dfb = pd.DataFrame(B, index=pd.DatetimeIndex(tb), columns=["BR", "BT", "BN"]).resample(f"{dt_sec}s").mean()
        dfp = pd.DataFrame({
            "VR": V[:, 0], "VT": V[:, 1], "VN": V[:, 2], "n": n, "T_eV": T_eV,
            "r_rs": np.full(len(tp), r_solo_rs),
            "Vsc_R": Vsc[:, 0], "Vsc_T": Vsc[:, 1], "Vsc_N": Vsc[:, 2],
        }, index=pd.DatetimeIndex(tp)).resample(f"{dt_sec}s").mean()
        dfs.append(dfb.join(dfp, how="inner"))
    if not dfs:
        return None
    df = pd.concat(dfs).sort_index()
    return df.loc[(df.index >= t0) & (df.index <= t1)]


def compute_stream_energetics(df, dt_sec, z_crits=(0.10, 0.15, 0.25, 0.50), bg_mode="median", compute_eps_noncol=True, min_samples=120):
    """
    Compute exact finite-amplitude MHD energy fluxes (normalized to 1 R_s in W/m^2),
    radial wave stress T_RR^wave (Pa), WKB proxies, conditional SB vs ambient decomposition,
    10-min patch vs inter-patch decomposition, and PC-007907 non-collinear cascade rate eps_noncol.
    """
    cols = ["BR", "BT", "BN", "VR", "VT", "VN", "n", "T_eV"]
    # Consistent physical gap interpolation (~12 s across all cadences) so 1s cadence does not drop short gaps
    interp_lim = max(int(round(12.0 / dt_sec)), 4)
    d = df.interpolate(method="linear", limit=interp_lim).dropna(subset=cols)
    if len(d) < min_samples:
        return None

    # SI units!
    B_T = d[["BR", "BT", "BN"]].values * 1e-9          # Tesla
    V_ms = d[["VR", "VT", "VN"]].values * 1e3          # m/s
    Vsc_ms = d[["Vsc_R", "Vsc_T", "Vsc_N"]].fillna(0.0).values * 1e3
    n_m3 = d["n"].values * 1e6                         # m^-3
    rho = n_m3 * MP                                    # kg m^-3 (protons; He ~ 1-4% noted in caveats)
    T_J = d["T_eV"].values * EV_TO_J                   # Joules (k_B T_p)
    r_rs = float(d["r_rs"].median())
    r_m = r_rs * RS_M
    scale_rs = r_rs**2                                 # (r / R_s)^2 area normalization factor

    B_mag = np.linalg.norm(B_T, axis=1)
    B0_mag = float(np.mean(B_mag))
    B_mean = np.mean(B_T, axis=0)
    rho0 = float(np.mean(rho))
    n0_cm3 = float(np.mean(d["n"].values))
    V_mean = np.mean(V_ms, axis=0)
    vR_bar = float(V_mean[0])
    v_mag_mean = float(np.mean(np.linalg.norm(V_ms, axis=1)))
    VA0 = float(B0_mag / np.sqrt(MU0 * rho0))
    MA = vR_bar / (VA0 + 1e-12)
    Tp_eV = float(np.mean(d["T_eV"].values))
    Tp_K = float(Tp_eV * EV_TO_J / KB)

    # Background field direction for switchback deflection z = 0.5*(1 - b_hat . b_bg_hat)
    if bg_mode == "median":
        B_bg = np.median(B_T, axis=0)
    elif bg_mode == "mean":
        B_bg = B_mean
    elif bg_mode == "parker":
        # Ideal Parker spiral direction at radius r_m with speed vR_bar and global polarity sign(median(BR))
        omega = 2.0 * np.pi / (25.38 * 86400.0)
        tan_phi = omega * r_m / max(vR_bar, 1e5)
        pol = 1.0 if np.median(B_T[:, 0]) >= 0 else -1.0
        B_bg = pol * np.array([1.0, -tan_phi, 0.0])
    else:
        B_bg = np.median(B_T, axis=0)
    B_bg_hat = B_bg / (np.linalg.norm(B_bg) + 1e-30)
    Phi_P_deg = float(np.degrees(np.arccos(np.clip(abs(B_bg_hat[0]), 0.0, 1.0))))
    pol_sign = +1.0 if B_bg_hat[0] >= 0 else -1.0  # +1 outward, -1 inward
    sigma_out = -pol_sign  # outward wave dv = sigma_out * db

    cos_th = np.clip((B_T @ B_bg_hat) / (B_mag + 1e-30), -1.0, 1.0)
    z = 0.5 * (1.0 - cos_th)
    zbar = float(np.mean(z))
    varz = float(np.var(z))

    # Fluctuations relative to stream mean
    dB = B_T - B_mean[None, :]
    dV = V_ms - V_mean[None, :]
    db_ms = dB / np.sqrt(MU0 * rho0)
    Eb = float(np.mean(np.sum(db_ms**2, axis=1)))
    Ev = float(np.mean(np.sum(dV**2, axis=1)))
    Ep = float(np.mean(np.sum((dV + db_ms)**2, axis=1)))
    Em = float(np.mean(np.sum((dV - db_ms)**2, axis=1)))
    sc_rect = float(sigma_out * (Ep - Em) / (Ep + Em + 1e-30))
    sr = float((Ev - Eb) / (Ev + Eb + 1e-30))
    alpha = float(sigma_out * np.mean(np.sum(dV * db_ms, axis=1)) / (Eb + 1e-30))

    # ================================================================
    # EXACT MHD ENERGY FLUXES (SI W/m^2, scaled by (r/R_s)^2 to 1 R_s)
    # ================================================================
    # Mass flux & magnetic flux (scaled to 1 R_s)
    mass_flux_rs = float(np.mean(rho * V_ms[:, 0]) * scale_rs)              # kg m^-2 s^-1 at 1 R_s
    mag_flux_rs = float(np.mean(B_T[:, 0]) * scale_rs * 1e9)               # nT * (r/R_s)^2 (signed)
    abs_mag_flux_rs = float(np.mean(np.abs(B_T[:, 0])) * scale_rs * 1e9)

    # Pointwise exact radial Poynting flux S_R = (1/mu0)*(v_R * B^2 - B_R * (v . B))
    S_R_pt = (V_ms[:, 0] * np.sum(B_T**2, axis=1) - B_T[:, 0] * np.sum(V_ms * B_T, axis=1)) / MU0
    # Mean Parker-spiral background Poynting flux S_R_bg = (1/mu0)*(v_mean_R * B_mean^2 - B_mean_R * (v_mean . B_mean))
    S_R_bg = float((V_mean[0] * np.dot(B_mean, B_mean) - B_mean[0] * np.dot(V_mean, B_mean)) / MU0)
    S_R_wave_pt = S_R_pt - S_R_bg  # exact fluctuating Poynting flux (includes cross-terms)

    # Pointwise exact kinetic flux (1/2) rho v^2 v_R
    v_sq = np.sum(V_ms**2, axis=1)
    V_mean_sq = float(np.dot(V_mean, V_mean))  # |V_mean|^2 = vR_bar^2 + vT_bar^2 + vN_bar^2 (excludes mean corotation!)
    F_K_pt = 0.5 * rho * v_sq * V_ms[:, 0]
    F_K_meanflow = float(0.5 * np.mean(rho * V_ms[:, 0]) * V_mean_sq)  # mean-flow kinetic energy carried by mass flux
    # Pointwise exact kinetic wave/jet flux excess relative to full 3D mean flow V_mean:
    F_K_wave_pt = 0.5 * rho * (v_sq - V_mean_sq) * V_ms[:, 0]
    # Also quiet-referenced kinetic jet excess relative to quiet speed v_quiet (median V_R where z <= 0.10)
    m_q0 = z <= 0.10
    v_quiet = float(np.median(V_ms[m_q0, 0])) if np.sum(m_q0) >= 20 else float(np.percentile(V_ms[:, 0], 20))
    F_K_jet_pt = 0.5 * rho * (v_sq - v_quiet**2) * V_ms[:, 0]

    # Exact total wave energy flux (fluctuating Poynting + kinetic wave excess) at 1 R_s [W/m^2]:
    F_w_exact_pt = S_R_wave_pt + F_K_wave_pt
    W_S_tot = float(np.mean(S_R_pt) * scale_rs)
    W_S_bg = float(S_R_bg * scale_rs)
    W_S_wave = float(np.mean(S_R_wave_pt) * scale_rs)
    W_K_tot = float(np.mean(F_K_pt) * scale_rs)
    W_K_mean = float(F_K_meanflow * scale_rs)
    W_K_wave = float(np.mean(F_K_wave_pt) * scale_rs)
    W_w_exact = float(np.mean(F_w_exact_pt) * scale_rs)

    # Compare against WKB wave energy flux formulas:
    # (1) True Alfvén WKB (equal E_K + E_B = dB^2/mu0): (3/2*v_bar + VA)*<dB^2>/mu0
    dB2_pt = np.sum(dB**2, axis=1)
    dV2_pt = np.sum(dV**2, axis=1)
    W_w_WKB_true = float((1.5 * vR_bar + VA0) * (np.mean(dB2_pt) / MU0) * scale_rs)
    # (2) Rivera et al. (2025 Eq. 5 literal text): (3/2*v_bar + VA)*<dB^2>/(2*mu0)
    W_w_Rivera_half = 0.5 * W_w_WKB_true
    # (3) Empirical general-alpha WKB: v_bar*(0.5*rho*<dV^2> + <dB^2>/mu0) + VA*sigma_out*rho*<dV.db> (exact linear MHD Poynting + KE!)
    # Note: for alpha=1, this equals (3/2*v_bar + VA)*<dB^2>/mu0!
    W_w_WKB_emp = float((vR_bar * (0.5 * rho0 * Ev + np.mean(dB2_pt) / MU0) + VA0 * (alpha * np.mean(dB2_pt) / MU0)) * scale_rs)
    # (4) Theorem 2 analytical prediction (for radial field Phi_P=0, constant |B|, constant rho)
    # F_w_exact(vb, alpha, zbar, varz)
    vb_s = vR_bar
    F_w_th2 = 2.0 * rho0 * (VA0**2) * (
        -4*VA0*alpha**3*varz*zbar + 2*VA0*alpha**3*varz + 4*VA0*alpha*varz*zbar - 2*VA0*alpha*varz
        + 4*VA0*alpha*zbar**3 - 6*VA0*alpha*zbar**2 + 2*VA0*alpha*zbar
        + 2*alpha**2*varz*vb_s - alpha**2*vb_s*zbar**2 + alpha**2*vb_s*zbar
        - 2*varz*vb_s - 2*vb_s*zbar**2 + 2*vb_s*zbar
    )
    W_w_th2 = float(F_w_th2 * scale_rs)

    # Enthalpy (proton only, 5/2 n kB T v_R) & Gravitational energy flux (relative to 1 R_s: GM*(1/R_s - 1/r))
    W_H_p = float(np.mean(2.5 * n_m3 * T_J * V_ms[:, 0]) * scale_rs)
    W_G = float(mass_flux_rs * G_MSUN * (1.0 / RS_M - 1.0 / r_m))

    # ================================================================
    # EXACT RADIAL WAVE STRESS T_RR^wave & SPHERICAL ANISOTROPY (Pa)
    # ================================================================
    # T_RR^Max_wave = (<B_perp^2 - B_R^2> - (B_mean_perp^2 - B_mean_R^2)) / (2*mu0)
    #               = (<dB_T^2 + dB_N^2> - <dB_R^2>) / (2*mu0)
    # T_RR^Rey_wave = <rho * dV_R^2>
    dB_perp2_pt = dB[:, 1]**2 + dB[:, 2]**2
    dB_R2_pt = dB[:, 0]**2
    T_RR_Max_pt = (dB_perp2_pt - dB_R2_pt) / (2.0 * MU0)
    T_RR_Rey_pt = rho * (dV[:, 0]**2)
    T_RR_wave_pt = T_RR_Max_pt + T_RR_Rey_pt
    T_RR_wave = float(np.mean(T_RR_wave_pt))
    P_w_WKB = float(np.mean(dB2_pt) / (2.0 * MU0))
    # Theorem 3 exact prediction: P_w_WKB - 4*rho0*VA^2*(1 - alpha^2)*Var(z)
    T_RR_th3 = float(P_w_WKB - 4.0 * rho0 * (VA0**2) * (1.0 - alpha**2) * varz)
    # Transverse stress excess (T_TT + T_NN)^wave = (<dB_R^2>/mu0 + <rho*(dV_T^2 + dV_N^2)>)
    # Wait: check identity!
    # T_TT + T_NN = (B_R^2)/mu0 + rho*(v_T^2 + v_N^2). Subtracting mean-field (B_mean_R^2)/mu0 + rho0*(V_mean_T^2+V_mean_N^2):
    T_trans_wave = float(np.mean(dB_R2_pt) / MU0 + np.mean(rho * (dV[:, 1]**2 + dV[:, 2]**2)))
    A_sph = float(2.0 * T_RR_wave - T_trans_wave)

    # ================================================================
    # CONDITIONAL DECOMPOSITION: SWITCHBACKS (z > z_c) vs AMBIENT (z <= z_c)
    # ================================================================
    z_decomp = {}
    for zc in z_crits:
        msb = z > zc
        mamb = ~msb
        f_time = float(np.mean(msb))
        # Exact additive shares:
        # 1. Fluctuating Poynting flux S_R_wave
        sh_Swave = float(np.sum(S_R_wave_pt[msb]) / (np.sum(S_R_wave_pt) + 1e-30))
        # 2. Total Poynting flux S_R (positive definite at small Phi_P)
        sh_Stot = float(np.sum(S_R_pt[msb]) / (np.sum(S_R_pt) + 1e-30))
        # 3. Magnetic wave energy |dB|^2 (WKB energy & WKB wave pressure share!)
        sh_dB2 = float(np.sum(dB2_pt[msb]) / (np.sum(dB2_pt) + 1e-30))
        # 4. Kinetic fluctuation energy rho*|dV|^2
        ke_pt = rho * dV2_pt
        sh_dV2 = float(np.sum(ke_pt[msb]) / (np.sum(ke_pt) + 1e-30))
        # 5. Exact radial wave stress T_RR_wave
        sh_TRR = float(np.sum(T_RR_wave_pt[msb]) / (np.sum(T_RR_wave_pt) + 1e-30))
        # 6. Quiet-referenced kinetic-jet + fluctuating Poynting flux (positive-definite jet+EM energy flux!)
        fj_pt = np.maximum(F_K_jet_pt, 0.0) + np.maximum(S_R_wave_pt, 0.0)
        sh_jetEM = float(np.sum(fj_pt[msb]) / (np.sum(fj_pt) + 1e-30))
        # 7. Exact mean-referenced F_w_exact (note: ambient can be negative if v_amb < v_bar!)
        sh_Fw_exact = float(np.sum(F_w_exact_pt[msb]) / (np.sum(F_w_exact_pt) + 1e-30))
        # 8. Average switchback-only vs ambient-only flux densities (W/m^2 at 1 R_s)
        W_Sw_sb = float(np.mean(S_R_wave_pt[msb]) * scale_rs) if np.any(msb) else 0.0
        W_Sw_amb = float(np.mean(S_R_wave_pt[mamb]) * scale_rs) if np.any(mamb) else 0.0
        W_WKB_sb_contrib = W_w_WKB_true * sh_dB2
        W_WKB_amb_contrib = W_w_WKB_true * (1.0 - sh_dB2)
        z_decomp[f"zc_{zc:.2f}"] = dict(
            f_time_sb=f_time,
            share_S_wave=sh_Swave,
            share_S_tot=sh_Stot,
            share_dB2_WKB=sh_dB2,
            share_dV2=sh_dV2,
            share_TRR_exact=sh_TRR,
            share_jet_plus_Swave=sh_jetEM,
            share_Fw_exact_meanref=sh_Fw_exact,
            W_Swave_inside_SB=W_Sw_sb,
            W_Swave_outside_SB=W_Sw_amb,
            W_WKB_SB_contrib=W_WKB_sb_contrib,
            W_WKB_amb_contrib=W_WKB_amb_contrib,
            W_exact_SB_contrib_via_dB2=W_w_exact * sh_dB2,
            W_exact_Swave_SB_contrib=W_S_wave * sh_Swave,
        )

    # ================================================================
    # PATCH vs INTER-PATCH DECOMPOSITION (10-min mesoscale blocks)
    # ================================================================
    n_blk = max(int(round(600.0 / dt_sec)), 10)
    n_blocks = len(z) // n_blk
    patch_info = {}
    if n_blocks >= 4:
        blk_z = np.array([np.mean(z[i * n_blk:(i + 1) * n_blk]) for i in range(n_blocks)])
        blk_dB2 = np.array([np.sum(dB2_pt[i * n_blk:(i + 1) * n_blk]) for i in range(n_blocks)])
        blk_Sw = np.array([np.sum(S_R_wave_pt[i * n_blk:(i + 1) * n_blk]) for i in range(n_blocks)])
        blk_TRR = np.array([np.sum(T_RR_wave_pt[i * n_blk:(i + 1) * n_blk]) for i in range(n_blocks)])
        # Patch = 10-min block with mean z > 0.10 (active switchback patch)
        is_patch = blk_z > 0.10
        # Also inside patch blocks, separate discrete z > 0.25 vs intra-patch ambient z <= 0.25!
        m_patch_pt = np.zeros(len(z), dtype=bool)
        for i in range(n_blocks):
            if is_patch[i]:
                m_patch_pt[i * n_blk:(i + 1) * n_blk] = True
        tot_dB2 = float(np.sum(dB2_pt[:n_blocks * n_blk]) + 1e-30)
        tot_Sw = float(np.sum(S_R_wave_pt[:n_blocks * n_blk]) + 1e-30)
        tot_TRR = float(np.sum(T_RR_wave_pt[:n_blocks * n_blk]) + 1e-30)
        m_p_sb = m_patch_pt & (z > 0.25)
        m_p_amb = m_patch_pt & (z <= 0.25)
        m_ip_sb = (~m_patch_pt) & (z > 0.25)
        m_ip_amb = (~m_patch_pt) & (z <= 0.25)
        patch_info = dict(
            n_10min_blocks=int(n_blocks),
            frac_patch_blocks=float(np.mean(is_patch)),
            patch_share_dB2=float(np.sum(blk_dB2[is_patch]) / tot_dB2),
            patch_share_Swave=float(np.sum(blk_Sw[is_patch]) / tot_Sw),
            patch_share_TRR=float(np.sum(blk_TRR[is_patch]) / tot_TRR),
            # 4-way partition (summing to 1.0): patch discrete SB, patch ambient, inter-patch SB, inter-patch quiet
            four_way_dB2=dict(
                patch_discrete_SB=float(np.sum(dB2_pt[:n_blocks * n_blk][m_p_sb[:n_blocks * n_blk]]) / tot_dB2),
                patch_ambient=float(np.sum(dB2_pt[:n_blocks * n_blk][m_p_amb[:n_blocks * n_blk]]) / tot_dB2),
                interpatch_SB=float(np.sum(dB2_pt[:n_blocks * n_blk][m_ip_sb[:n_blocks * n_blk]]) / tot_dB2),
                interpatch_quiet=float(np.sum(dB2_pt[:n_blocks * n_blk][m_ip_amb[:n_blocks * n_blk]]) / tot_dB2),
            ),
            four_way_TRR=dict(
                patch_discrete_SB=float(np.sum(T_RR_wave_pt[:n_blocks * n_blk][m_p_sb[:n_blocks * n_blk]]) / tot_TRR),
                patch_ambient=float(np.sum(T_RR_wave_pt[:n_blocks * n_blk][m_p_amb[:n_blocks * n_blk]]) / tot_TRR),
                interpatch_SB=float(np.sum(T_RR_wave_pt[:n_blocks * n_blk][m_ip_sb[:n_blocks * n_blk]]) / tot_TRR),
                interpatch_quiet=float(np.sum(T_RR_wave_pt[:n_blocks * n_blk][m_ip_amb[:n_blocks * n_blk]]) / tot_TRR),
            ),
        )

    # ================================================================
    # PC-007907 LINK: NON-COLLINEAR CASCADE RATE eps_noncol (J/kg/s)
    # ================================================================
    eps_noncol_val = np.nan
    eps_cyl_val = np.nan
    if compute_eps_noncol and len(d) >= 300:
        Vrel_vec = np.mean((V_ms - Vsc_ms) / 1e3, axis=0)  # km/s
        Vrel_mag = float(np.linalg.norm(Vrel_vec))
        b_kms = B_T / np.sqrt(MU0 * rho0) / 1e3
        V_kms = V_ms / 1e3
        lags = [15, 30, 60, 120, 240] if r_rs < 50 else [40, 80, 160, 320, 600]
        e_n_list, e_t_list = [], []
        for tau in lags:
            st = int(round(tau / dt_sec))
            if st <= 0 or st >= len(B_T) // 3:
                continue
            ell = -Vrel_vec * tau
            ell_m = Vrel_mag * tau
            dVi = V_kms[st:] - V_kms[:-st]
            dbi = b_kms[st:] - b_kms[:-st]
            Bm = 0.5 * (B_T[st:] + B_T[:-st])
            Bmm = np.linalg.norm(Bm, axis=1)
            vb = Bmm > 1e-12
            eB = np.divide(Bm, Bmm[:, None], out=np.zeros_like(Bm), where=vb[:, None])
            lpv = ell[None, :] - (eB @ ell)[:, None] * eB
            lpm = np.linalg.norm(lpv, axis=1)
            vlp = vb & (lpm > 1e-3 * ell_m)
            if np.sum(vlp) < 30:
                continue
            elp = lpv[vlp] / lpm[vlp, None]
            dVi, dbi, eB = dVi[vlp], dbi[vlp], eB[vlp]
            db2 = np.sum(dbi**2, axis=1)
            dv2 = np.sum(dVi**2, axis=1)
            dvdb = np.sum(dVi * dbi, axis=1)
            dv_o = dVi - (dvdb / (db2 + 1e-30))[:, None] * dbi
            Y_non = (dv2 + db2)[:, None] * dv_o
            Y_tot = (dv2 + db2)[:, None] * dVi - (2.0 * dvdb)[:, None] * dbi
            Yn_p = Y_non - np.sum(Y_non * eB, axis=1)[:, None] * eB
            Yt_p = Y_tot - np.sum(Y_tot * eB, axis=1)[:, None] * eB
            lpm_mean = float(np.mean(lpm[vlp]))
            e_n_list.append(float(-0.5 * np.mean(np.sum(Yn_p * elp, axis=1)) / lpm_mean * 1e6))
            e_t_list.append(float(-0.5 * np.mean(np.sum(Yt_p * elp, axis=1)) / lpm_mean * 1e6))
        if e_n_list:
            eps_noncol_val = float(np.mean(e_n_list))
            eps_cyl_val = float(np.mean(e_t_list))

    # Block-bootstrap 95% CIs on W_w_exact, W_w_WKB_true, T_RR_wave, and zc=0.25 share_dB2_WKB
    blk_len = max(int(round(300.0 / dt_sec)), 10)  # 5-min blocks
    nb = len(z) // blk_len
    ci_boot = {}
    if nb >= 4:
        rng = np.random.default_rng(42)
        b_Fw = np.array([np.mean(F_w_exact_pt[i * blk_len:(i + 1) * blk_len]) * scale_rs for i in range(nb)])
        b_WKB = np.array([(1.5 * vR_bar + VA0) * (np.mean(dB2_pt[i * blk_len:(i + 1) * blk_len]) / MU0) * scale_rs for i in range(nb)])
        b_TRR = np.array([np.mean(T_RR_wave_pt[i * blk_len:(i + 1) * blk_len]) for i in range(nb)])
        b_sb_dB2 = np.array([np.sum(dB2_pt[i * blk_len:(i + 1) * blk_len][z[i * blk_len:(i + 1) * blk_len] > 0.25]) for i in range(nb)])
        b_all_dB2 = np.array([np.sum(dB2_pt[i * blk_len:(i + 1) * blk_len]) for i in range(nb)])
        idx = rng.integers(0, nb, size=(500, nb))
        ci_boot = dict(
            W_w_exact_ci95=[float(np.percentile(b_Fw[idx].mean(axis=1), 2.5)), float(np.percentile(b_Fw[idx].mean(axis=1), 97.5))],
            W_w_WKB_ci95=[float(np.percentile(b_WKB[idx].mean(axis=1), 2.5)), float(np.percentile(b_WKB[idx].mean(axis=1), 97.5))],
            T_RR_ci95=[float(np.percentile(b_TRR[idx].mean(axis=1), 2.5)), float(np.percentile(b_TRR[idx].mean(axis=1), 97.5))],
            share_dB2_zc025_ci95=[
                float(np.percentile(b_sb_dB2[idx].sum(axis=1) / (b_all_dB2[idx].sum(axis=1) + 1e-30), 2.5)),
                float(np.percentile(b_sb_dB2[idx].sum(axis=1) / (b_all_dB2[idx].sum(axis=1) + 1e-30), 97.5)),
            ],
        )

    return dict(
        n_samples=int(len(d)), r_rs=r_rs, r_au=r_rs / AU_RS,
        vR_kms=vR_bar / 1e3, v_mag_kms=v_mag_mean / 1e3, v_quiet_kms=v_quiet / 1e3,
        n_cm3=n0_cm3, B0_nT=B0_mag * 1e9, VA_kms=VA0 / 1e3, MA=MA,
        Tp_eV=Tp_eV, Tp_MK=Tp_K / 1e6, Phi_P_deg=Phi_P_deg, pol_sign=pol_sign,
        sc_rect=sc_rect, sr=sr, alpha=alpha, zbar=zbar, varz=varz,
        mass_flux_rs=mass_flux_rs, mag_flux_rs=mag_flux_rs, abs_mag_flux_rs=abs_mag_flux_rs,
        W_K_tot=W_K_tot, W_K_mean=W_K_mean, W_K_wave=W_K_wave,
        W_S_tot=W_S_tot, W_S_bg=W_S_bg, W_S_wave=W_S_wave,
        W_H_p=W_H_p, W_G=W_G,
        W_w_exact=W_w_exact, W_w_WKB_true=W_w_WKB_true, W_w_Rivera_half=W_w_Rivera_half,
        W_w_WKB_emp=W_w_WKB_emp, W_w_th2_pred=W_w_th2,
        ratio_W_exact_over_WKB=W_w_exact / (W_w_WKB_true + 1e-30),
        T_RR_wave=T_RR_wave, P_w_WKB=P_w_WKB, T_RR_th3_pred=T_RR_th3,
        ratio_TRR_over_PwWKB=T_RR_wave / (P_w_WKB + 1e-30),
        T_trans_wave=T_trans_wave, A_sph=A_sph, A_sph_over_2TRR=A_sph / (2.0 * T_RR_wave + 1e-30),
        eps_noncol=eps_noncol_val, eps_cyl=eps_cyl_val,
        z_decomp=z_decomp, patch_info=patch_info, ci_boot=ci_boot,
    )


def pair_conjunction_budget(psp, solo):
    """
    Compute two-point flux-tube energy/momentum budget between PSP (r1) and SolO (r2),
    normalizing SolO by expansion factor f_M = mass_flux_PSP / mass_flux_SolO (just like Rivera 2024!).
    """
    r1, r2 = psp["r_rs"] * RS_M, solo["r_rs"] * RS_M
    f_M = psp["mass_flux_rs"] / (solo["mass_flux_rs"] + 1e-30)
    f_B = abs(psp["mag_flux_rs"]) / (abs(solo["mag_flux_rs"]) + 1e-30)
    pol_match = (psp["pol_sign"] == solo["pol_sign"])

    # Observed changes (SolO scaled by f_M minus PSP, in W/m^2 at 1 R_s):
    dW_K_mean = f_M * solo["W_K_mean"] - psp["W_K_mean"]
    dW_K_tot = f_M * solo["W_K_tot"] - psp["W_K_tot"]
    dW_G = f_M * solo["W_G"] - psp["W_G"]
    dW_H_p = f_M * solo["W_H_p"] - psp["W_H_p"]
    dW_w_exact = psp["W_w_exact"] - f_M * solo["W_w_exact"]        # wave energy LOST (>0)
    dW_w_WKB = psp["W_w_WKB_true"] - f_M * solo["W_w_WKB_true"]    # true WKB wave energy LOST
    dW_w_Rivera_half = psp["W_w_Rivera_half"] - f_M * solo["W_w_Rivera_half"]

    # Observed proton polytropic index gamma_p between PSP and SolO:
    gamma_p = 1.0 + np.log(solo["Tp_eV"] / psp["Tp_eV"]) / np.log(solo["n_cm3"] / psp["n_cm3"])
    # Non-adiabatic proton heating integral along flux tube (power-law profiles between r1 and r2):
    # Q_p = n_p k_B T_p v_R * (5/3 - gamma_p)/(gamma_p - 1) * (-d ln n_p / dr)
    # Using exact radial grid integration (500 log-spaced points from r1 to r2):
    rr = np.geomspace(r1, r2, 500)
    ln_frac = np.log(rr / r1) / np.log(r2 / r1)
    u_r = psp["vR_kms"] * 1e3 * ((solo["vR_kms"] / psp["vR_kms"]) ** ln_frac)
    f_r = 1.0 * (f_M ** ln_frac)
    area_rs = f_r * ((rr / RS_M) ** 2)
    n_r = psp["n_cm3"] * 1e6 * ((solo["n_cm3"] / psp["n_cm3"]) ** ln_frac)
    Tp_r = psp["Tp_eV"] * EV_TO_J * ((solo["Tp_eV"] / psp["Tp_eV"]) ** ln_frac)
    # Exact proton heating rate per volume: q_p = u_r * (n_r * (3/2) dTp/dr - Tp_r * dn_r/dr)
    dTp_dr = np.gradient(Tp_r, rr)
    dn_dr = np.gradient(n_r, rr)
    q_p_nonad = u_r * (1.5 * n_r * dTp_dr - Tp_r * dn_dr)  # W m^-3 (>0 if heated above adiabatic!)
    W_heat_p_nonad = float(np.trapezoid(area_rs * q_p_nonad, rr))

    # Adiabatic vs observed kinetic+gravitational gain (non-adiabatic proton work + excess acceleration):
    # Wave-pressure mechanical work:
    # (A) WKB wave pressure force: -dP_w/dr
    Pw1, Pw2 = max(psp["P_w_WKB"], 1e-18), max(solo["P_w_WKB"], 1e-18)
    Pw_r = Pw1 * ((Pw2 / Pw1) ** ln_frac)
    W_mech_WKB = float(np.trapezoid(area_rs * u_r * (-np.gradient(Pw_r, rr)), rr))

    # (B) Exact finite-amplitude stress force: -(dT_RR/dr + A_sph/r)
    TRR1, TRR2 = max(psp["T_RR_wave"], 1e-18), max(solo["T_RR_wave"], 1e-18)
    TRR_r = TRR1 * ((TRR2 / TRR1) ** ln_frac)
    # Interpolate spherical anisotropy directly in Pa (avoids 1/TRR blowup if TRR -> 0)
    Asph_r = psp["A_sph"] * ((solo["T_RR_wave"] / TRR1) ** ln_frac) if psp["T_RR_wave"] > 0 else 0.0
    if psp["T_RR_wave"] > 0 and solo["T_RR_wave"] > 0:
        ar1 = psp["A_sph"] / TRR1
        ar2 = solo["A_sph"] / TRR2
        Asph_r = TRR_r * (ar1 + (ar2 - ar1) * ln_frac)
    else:
        Asph_r = np.zeros_like(TRR_r)
    W_mech_exact = float(np.trapezoid(area_rs * u_r * (-np.gradient(TRR_r, rr) - Asph_r / rr), rr))
    W_mech_TRR_only = float(np.trapezoid(area_rs * u_r * (-np.gradient(TRR_r, rr)), rr))

    # Dissipative heating inferred from wave energy loss minus mechanical work:
    W_diss_exact = dW_w_exact - W_mech_exact
    W_diss_WKB = dW_w_WKB - W_mech_WKB

    # PC-007907 link: integrate rho(r) * eps_noncol(r) along the flux tube (when both endpoints > 0)
    W_turb_noncol = np.nan
    if np.isfinite(psp["eps_noncol"]) and np.isfinite(solo["eps_noncol"]) and psp["eps_noncol"] > 0 and solo["eps_noncol"] > 0:
        eps_r = psp["eps_noncol"] * ((solo["eps_noncol"] / psp["eps_noncol"]) ** ln_frac)
        W_turb_noncol = float(np.trapezoid(area_rs * (n_r * MP) * eps_r, rr))

    # Conditional SB vs ambient flux LOST between PSP and SolO (for zc = 0.15, 0.25, 0.50):
    sb_loss = {}
    for zkey in ["zc_0.15", "zc_0.25", "zc_0.50"]:
        dW_WKB_sb = psp["z_decomp"][zkey]["W_WKB_SB_contrib"] - f_M * solo["z_decomp"][zkey]["W_WKB_SB_contrib"]
        dW_WKB_amb = psp["z_decomp"][zkey]["W_WKB_amb_contrib"] - f_M * solo["z_decomp"][zkey]["W_WKB_amb_contrib"]
        dW_Sw_sb = psp["z_decomp"][zkey]["W_exact_Swave_SB_contrib"] - f_M * solo["z_decomp"][zkey]["W_exact_Swave_SB_contrib"]
        dW_Sw_tot = psp["W_S_wave"] - f_M * solo["W_S_wave"]
        # SB share of radial wave-stress mechanical work (scaling TRR_r by z_decomp share_TRR_exact at each endpoint!)
        sT1 = psp["z_decomp"][zkey]["share_TRR_exact"]
        sT2 = solo["z_decomp"][zkey]["share_TRR_exact"]
        TRR_sb_r = TRR_r * np.clip(sT1 + (sT2 - sT1) * ln_frac, 0.0, 1.5)
        W_mech_sb_approx = float(np.trapezoid(area_rs * u_r * (-np.gradient(TRR_sb_r, rr)), rr))
        sb_loss[zkey] = dict(
            psp_f_time=psp["z_decomp"][zkey]["f_time_sb"],
            solo_f_time=solo["z_decomp"][zkey]["f_time_sb"],
            dW_WKB_SB=float(dW_WKB_sb),
            dW_WKB_amb=float(dW_WKB_amb),
            SB_frac_of_dW_WKB=float(dW_WKB_sb / (dW_w_WKB + 1e-30)),
            SB_frac_of_dW_Swave=float(dW_Sw_sb / (dW_Sw_tot + 1e-30)),
            W_mech_SB_TRR=W_mech_sb_approx,
            SB_frac_of_W_mech=float(W_mech_sb_approx / (W_mech_TRR_only + 1e-30)),
            dW_WKB_SB_over_nonad_heat_p=float(dW_WKB_sb / (W_heat_p_nonad + 1e-30)),
        )

    return dict(
        pol_match=pol_match, f_M=float(f_M), f_B=float(f_B), f_M_over_f_B=float(f_M / (f_B + 1e-30)),
        flux_tube_clean=bool(pol_match and 0.4 <= f_M <= 2.5 and 0.4 <= f_M / (f_B + 1e-30) <= 2.5),
        dv_kms=float(solo["vR_kms"] - psp["vR_kms"]),
        gamma_p=float(gamma_p),
        dW_K_mean=float(dW_K_mean), dW_K_tot=float(dW_K_tot), dW_G=float(dW_G), dW_H_p=float(dW_H_p),
        dW_KplusG=float(dW_K_mean + dW_G),
        W_heat_p_nonad=W_heat_p_nonad,
        dW_w_exact=float(dW_w_exact), dW_w_WKB=float(dW_w_WKB), dW_w_Rivera_half=float(dW_w_Rivera_half),
        W_mech_exact=W_mech_exact, W_mech_TRR_only=W_mech_TRR_only, W_mech_WKB=W_mech_WKB,
        W_diss_exact=float(W_diss_exact), W_diss_WKB=float(W_diss_WKB),
        W_turb_noncol=W_turb_noncol,
        ratio_W_mech_exact_over_WKB=float(W_mech_exact / (W_mech_WKB + 1e-30)),
        ratio_dW_w_exact_over_WKB=float(dW_w_exact / (dW_w_WKB + 1e-30)),
        ratio_W_mech_over_dW_KplusG=float(W_mech_exact / (dW_K_mean + dW_G + 1e-30)),
        ratio_W_diss_exact_over_W_heat_p=float(W_diss_exact / (W_heat_p_nonad + 1e-30)),
        sb_loss=sb_loss,
    )


def main():
    t0 = time.time()
    download_conjunction_files()
    print(f"Conjunction files ready in {time.time()-t0:.1f}s")

    results = {}
    summary_rows = []
    for c in CONJUNCTIONS:
        cid = c["id"]
        df_p = load_psp_range(c["psp_start"], c["psp_end"], dt_sec=3)
        df_s = load_solo_range(c["solo_start"], c["solo_end"], c["r_solo_rs"], dt_sec=4)
        if df_p is None or df_s is None:
            print(f"SKIP {cid}: missing data (p={df_p is not None}, s={df_s is not None})")
            continue
        ep_p = compute_stream_energetics(df_p, dt_sec=3)
        ep_s = compute_stream_energetics(df_s, dt_sec=4)
        if ep_p is None or ep_s is None:
            print(f"SKIP {cid}: insufficient valid samples")
            continue
        bud = pair_conjunction_budget(ep_p, ep_s)
        results[cid] = dict(meta=c, psp=ep_p, solo=ep_s, budget=bud)

        summary_rows.append(dict(
            id=cid, type=c["type_hint"], clean=bud["flux_tube_clean"],
            r_psp=round(ep_p["r_rs"], 1), r_solo=round(ep_s["r_rs"], 1),
            v_psp=round(ep_p["vR_kms"], 0), v_solo=round(ep_s["vR_kms"], 0), dv=round(bud["dv_kms"], 0),
            sc_psp=round(ep_p["sc_rect"], 2), alpha_psp=round(ep_p["alpha"], 2), zbar_psp=round(ep_p["zbar"], 3),
            f_M=round(bud["f_M"], 2), f_M_over_f_B=round(bud["f_M_over_f_B"], 2),
            gamma_p=round(bud["gamma_p"], 2),
            W_w_ex_psp=round(ep_p["W_w_exact"], 2), W_w_WKB_psp=round(ep_p["W_w_WKB_true"], 2),
            W_w_RivH_psp=round(ep_p["W_w_Rivera_half"], 2),
            TRR_over_Pw_psp=round(ep_p["ratio_TRR_over_PwWKB"], 2),
            dW_w_ex=round(bud["dW_w_exact"], 2), dW_w_WKB=round(bud["dW_w_WKB"], 2),
            W_mech_ex=round(bud["W_mech_exact"], 2), W_mech_WKB=round(bud["W_mech_WKB"], 2),
            W_diss_ex=round(bud["W_diss_exact"], 2), W_heat_p=round(bud["W_heat_p_nonad"], 2),
            W_turb_noncol=round(bud["W_turb_noncol"], 2) if np.isfinite(bud["W_turb_noncol"]) else np.nan,
            SB_f_time_025=round(ep_p["z_decomp"]["zc_0.25"]["f_time_sb"], 3),
            SB_sh_dB2_025=round(ep_p["z_decomp"]["zc_0.25"]["share_dB2_WKB"], 3),
            SB_sh_Sw_025=round(ep_p["z_decomp"]["zc_0.25"]["share_S_wave"], 3),
            SB_sh_TRR_025=round(ep_p["z_decomp"]["zc_0.25"]["share_TRR_exact"], 3),
            SB_loss_frac_025=round(bud["sb_loss"]["zc_0.25"]["SB_frac_of_dW_WKB"], 3),
        ))

    # Convergence checks on Ep3a (Rivera 2024 benchmark) & Ep4:
    # 1. Cadence convergence (1s, 3s, 10s, 60s) on Ep3a PSP (both joined MAG+SPI with fixed 12s gap limit AND MAG-only!)
    conv = {"cadence_Ep3a_PSP": {}, "cadence_Ep3a_PSP_MAGonly": {}, "bg_mode_Ep3a_PSP": {}}
    mp_ep3a = find_cached("psp_mag_20220225.cdf")
    cm_ep3a = cdflib.CDF(mp_ep3a)
    tb_ep3a = pd.DatetimeIndex(cdflib.cdfepoch.to_datetime(cm_ep3a.varget("epoch_mag_RTN_4_Sa_per_Cyc")))
    B_ep3a = cm_ep3a.varget("psp_fld_l2_mag_RTN_4_Sa_per_Cyc").astype(np.float64)
    B_ep3a[~np.isfinite(B_ep3a).all(axis=1) | (np.abs(B_ep3a) > 10000).any(axis=1)] = np.nan
    df_mag_raw = pd.DataFrame(B_ep3a, index=tb_ep3a, columns=["BR", "BT", "BN"])
    df_mag_raw = df_mag_raw.loc[(df_mag_raw.index >= pd.Timestamp("2022-02-25 15:00")) & (df_mag_raw.index <= pd.Timestamp("2022-02-25 16:40"))]
    for dt_c in [1, 3, 10, 60]:
        df_c = load_psp_range("2022-02-25 15:00", "2022-02-25 16:40", dt_sec=dt_c)
        if df_c is not None:
            ec = compute_stream_energetics(df_c, dt_sec=dt_c, compute_eps_noncol=False, min_samples=50)
            if ec:
                conv["cadence_Ep3a_PSP"][f"dt_{dt_c}s"] = dict(
                    n_samples=ec["n_samples"],
                    W_w_exact=ec["W_w_exact"], W_w_WKB_true=ec["W_w_WKB_true"],
                    T_RR_wave=ec["T_RR_wave"], ratio_TRR_Pw=ec["ratio_TRR_over_PwWKB"],
                    zbar=ec["zbar"], f_time_025=ec["z_decomp"]["zc_0.25"]["f_time_sb"],
                    share_dB2_025=ec["z_decomp"]["zc_0.25"]["share_dB2_WKB"],
                    share_Sw_025=ec["z_decomp"]["zc_0.25"]["share_S_wave"],
                )
        bm_r = df_mag_raw.resample(f"{dt_c}s").mean().dropna()
        Bm = bm_r.values
        Bmag_m = np.linalg.norm(Bm, axis=1)
        Bbg_m = np.median(Bm, axis=0); Bbg_m /= np.linalg.norm(Bbg_m)
        zm = 0.5 * (1.0 - np.clip((Bm @ Bbg_m) / (Bmag_m + 1e-30), -1.0, 1.0))
        dB2m = np.sum((Bm - np.mean(Bm, axis=0)[None, :])**2, axis=1)
        conv["cadence_Ep3a_PSP_MAGonly"][f"dt_{dt_c}s"] = dict(
            n_samples=int(len(zm)), zbar=float(np.mean(zm)),
            f_time_025=float(np.mean(zm > 0.25)),
            share_dB2_025=float(np.sum(dB2m[zm > 0.25]) / (np.sum(dB2m) + 1e-30)),
        )
    df_ep3a = load_psp_range("2022-02-25 15:00", "2022-02-25 16:40", dt_sec=3)
    for bm in ["median", "mean", "parker"]:
        eb = compute_stream_energetics(df_ep3a, dt_sec=3, bg_mode=bm, compute_eps_noncol=False)
        if eb:
            conv["bg_mode_Ep3a_PSP"][bm] = dict(
                zbar=eb["zbar"], f_time_025=eb["z_decomp"]["zc_0.25"]["f_time_sb"],
                share_dB2_025=eb["z_decomp"]["zc_0.25"]["share_dB2_WKB"],
                share_Sw_025=eb["z_decomp"]["zc_0.25"]["share_S_wave"],
                share_TRR_025=eb["z_decomp"]["zc_0.25"]["share_TRR_exact"],
            )

    # Also test running-background (1h rolling mean) sensitivity on Ep4_2022Jun_Fast (12-hr window)
    conv["window_detrend_Ep4_PSP"] = {}
    df_ep4 = load_psp_range("2022-05-31 00:00", "2022-05-31 12:00", dt_sec=3)
    if df_ep4 is not None:
        # Full 12h vs 4h vs 1h sub-block averages
        for dur_h in [1, 4, 12]:
            t_start = pd.Timestamp("2022-05-31 00:00")
            sub_res = []
            for h0 in range(0, 12, dur_h):
                s = df_ep4.loc[(df_ep4.index >= t_start + pd.Timedelta(hours=h0)) & (df_ep4.index < t_start + pd.Timedelta(hours=h0 + dur_h))]
                e = compute_stream_energetics(s, dt_sec=3, compute_eps_noncol=False)
                if e:
                    sub_res.append(e)
            if sub_res:
                conv["window_detrend_Ep4_PSP"][f"win_{dur_h}h"] = dict(
                    n_blocks=len(sub_res),
                    W_w_exact=float(np.mean([x["W_w_exact"] for x in sub_res])),
                    W_w_WKB_true=float(np.mean([x["W_w_WKB_true"] for x in sub_res])),
                    ratio_TRR_Pw=float(np.mean([x["ratio_TRR_over_PwWKB"] for x in sub_res])),
                    zbar=float(np.mean([x["zbar"] for x in sub_res])),
                    share_dB2_025=float(np.mean([x["z_decomp"]["zc_0.25"]["share_dB2_WKB"] for x in sub_res])),
                    share_Sw_025=float(np.mean([x["z_decomp"]["zc_0.25"]["share_S_wave"] for x in sub_res])),
                )

    out = dict(conjunctions=results, convergence=conv, elapsed_sec=round(time.time() - t0, 1))
    with open(os.path.join(OUT_DIR, "conjunction_results.json"), "w") as f:
        json.dump(out, f, indent=2)
    df_sum = pd.DataFrame(summary_rows)
    df_sum.to_csv(os.path.join(OUT_DIR, "conjunction_summary.csv"), index=False)

    print(f"\nDONE conjunctions in {out['elapsed_sec']}s!")
    print(df_sum.to_string(index=False))
    print("\n=== Patch vs Inter-Patch 4-Way Decomposition (dB^2 & T_RR) ===")
    for cid, d in results.items():
        pi = d["psp"]["patch_info"]
        if pi:
            print(f"  {cid}: patch_blk_frac={pi['frac_patch_blocks']:.2f}, patch_dB2={pi['patch_share_dB2']*100:.1f}%, "
                  f"4-way dB2={ {k: round(v*100,1) for k,v in pi['four_way_dB2'].items()} }")
    print("\n=== Ep3a Convergence ===")
    print(json.dumps(conv, indent=2))


if __name__ == "__main__":
    main()
