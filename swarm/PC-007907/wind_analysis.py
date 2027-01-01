#!/usr/bin/env python3
"""
Wind 1 au (2017-2019) Exact-Law Cascade & Switchback Diagnostic Pipeline (PC-007907).

1. Uses OMNI 1-min screening (or pre-identified dates) to fetch 3-second Wind MFI
   (wi_h0_mfi) and Wind 3DP (wi_pm_3dp) CDFs from NASA SPDF into ./.tmp/PC-007907/wind/.
2. Applies Bourouaine (2026, arXiv:2609.31886) selection criteria directly on 10-s
   resampled Wind GSE data (V0 <= 500 km/s, Cn, CB, CV < 0.15, |sigma_c| > 0.5,
   |phi0 - phim| < 10 deg, |psi0 - psim| < 10 deg) and classifies SB vs NSB vs INT.
3. Computes & compares:
   - Bourouaine (2026) conditioned perpendicular PP98 (r <= 0.2), comparing
     n = l_hat vs true cylindrical lateral normal n = e_lperp, and local B_l vs
     global sector B0 polarity labeling.
   - r_cut sweep: r <= {0.1, 0.2, 0.4, 1.0, inf} + isotropic PP98.
   - Theorem 2 exact collinear/residual-energy vs orthogonal inward-wave split of Y^out, Y^in, Y^tot.
   - Leading vs trailing switchback edge asymmetry & magnetic skewness <db_l |db|^2>.
   - Compressible Andres-Sahraoui (2017) flux decomposition (F_I, F_1, F_2).
   - Pair-conditioned spatial decomposition (QQ quiet-quiet, BD boundary-crossing, SS inside-SB)
     and theta_vB-matched transfer rates.
   - Cadence convergence (3s, 10s, 30s), interval-length sensitivity (4h, 8h),
     expanding-wind KHM ratio Pi_exp, and 1000-resample interval bootstrap 95% CIs.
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
KB = 1.380649e-23
CACHE_DIR = ".tmp/PC-007907/wind"
OUT_DIR = os.path.dirname(os.path.abspath(__file__))
os.makedirs(CACHE_DIR, exist_ok=True)
os.makedirs(OUT_DIR, exist_ok=True)


def fetch_file(url, dest):
    if os.path.exists(dest) and os.path.getsize(dest) > 10000:
        return dest
    for attempt in range(3):
        try:
            r = requests.get(url, timeout=30)
            if r.status_code == 200 and len(r.content) > 10000:
                with open(dest, "wb") as f:
                    f.write(r.content)
                return dest
        except Exception:
            time.sleep(1.0)
    return None


def get_spdf_file_map(base_url):
    r = requests.get(base_url, timeout=20)
    files = re.findall(r'href="([^"]+_(\d{8})_v\d+\.cdf)"', r.text)
    fmap = {}
    for fn, dt in files:
        fmap[dt] = base_url + fn
    return fmap


def download_wind_days(dates):
    """Download Wind MFI h0 and 3DP pm CDFs for given YYYYMMDD dates (max 2 threads)."""
    mfi_maps = {}
    pm_maps = {}
    for yr in sorted({d[:4] for d in dates}):
        mfi_maps.update(get_spdf_file_map(f"https://spdf.gsfc.nasa.gov/pub/data/wind/mfi/mfi_h0/{yr}/"))
        pm_maps.update(get_spdf_file_map(f"https://spdf.gsfc.nasa.gov/pub/data/wind/3dp/3dp_pm/{yr}/"))

    tasks = []
    for d in dates:
        if d in mfi_maps and d in pm_maps:
            tasks.append((mfi_maps[d], os.path.join(CACHE_DIR, f"mfi_{d}.cdf")))
            tasks.append((pm_maps[d], os.path.join(CACHE_DIR, f"pm_{d}.cdf")))

    def _work(args):
        return fetch_file(args[0], args[1])

    with ThreadPoolExecutor(max_workers=2) as ex:
        list(ex.map(_work, tasks))
    avail = [d for d in dates if os.path.exists(os.path.join(CACHE_DIR, f"mfi_{d}.cdf"))
             and os.path.exists(os.path.join(CACHE_DIR, f"pm_{d}.cdf"))]
    return avail


def load_wind_day(date_str, dt_sec=10, shift_3dp_sec=0.0):
    """Load and merge 3s Wind MFI (CDF or AMDA HAPI CSV) + 3DP PM onto uniform dt_sec grid (GSE, nT, km/s, cm^-3, eV)."""
    mfi_p = os.path.join(CACHE_DIR, f"mfi_{date_str}.cdf")
    mfi_csv = os.path.join(CACHE_DIR, f"mfi_{date_str}.csv")
    pm_p = os.path.join(CACHE_DIR, f"pm_{date_str}.cdf")
    try:
        if os.path.exists(mfi_p) and os.path.getsize(mfi_p) > 5000:
            cm = cdflib.CDF(mfi_p)
            t_b = cdflib.cdfepoch.to_datetime(cm.varget("Epoch3"))
            B = cm.varget("B3GSE").astype(np.float64)
        elif os.path.exists(mfi_csv) and os.path.getsize(mfi_csv) > 5000:
            dfb_raw = pd.read_csv(mfi_csv, header=None, names=["Time", "Bx", "By", "Bz"])
            t_b = pd.to_datetime(dfb_raw["Time"], utc=True).dt.tz_localize(None)
            B = dfb_raw[["Bx", "By", "Bz"]].astype(np.float64).values
        else:
            return None
        bad_b = (np.abs(B) > 500.0).any(axis=1) | ~np.isfinite(B).all(axis=1)
        B[bad_b] = np.nan

        cp = cdflib.CDF(pm_p)
        t_p = pd.to_datetime(cp.varget("TIME") + shift_3dp_sec, unit="s", utc=False)
        V = cp.varget("P_VELS").astype(np.float64)
        n = cp.varget("P_DENS").astype(np.float64)
        T = cp.varget("P_TEMP").astype(np.float64)  # eV in Wind 3DP PM
        valid = cp.varget("VALID")
        bad_p = (valid != 1) | (np.abs(V) > 2500.0).any(axis=1) | (n <= 0.05) | (n > 200.0) | ~np.isfinite(V).all(axis=1) | ~np.isfinite(n)
        V[bad_p] = np.nan
        n[bad_p] = np.nan
        T[bad_p | (T <= 0) | (T > 1e4)] = np.nan

        df_b = pd.DataFrame(B, index=pd.DatetimeIndex(t_b), columns=["Bx", "By", "Bz"])
        df_p = pd.DataFrame(
            {"Vx": V[:, 0], "Vy": V[:, 1], "Vz": V[:, 2], "n": n, "T_eV": T},
            index=pd.DatetimeIndex(t_p),
        )
        rule = f"{dt_sec}s"
        df_b = df_b.resample(rule).mean()
        df_p = df_p.resample(rule).mean()
        df = df_b.join(df_p, how="inner")
        return df
    except Exception:
        return None


def classify_interval(df_int, dphi_sb=40.0, dphi_nsb=30.0, strict=True, skip_cuts=False):
    """Apply Bourouaine (2026) selection & SB/NSB classification criteria."""
    good = df_int[["Bx", "By", "Bz", "Vx", "Vy", "Vz", "n"]].notna().all(axis=1).values
    if (not skip_cuts and good.mean() < 0.85) or good.mean() < 0.50:
        return None
    # Short linear interpolation for <= 30s gaps
    d = df_int.interpolate(method="linear", limit=3).dropna(subset=["Bx", "By", "Bz", "Vx", "Vy", "Vz", "n"])
    if (not skip_cuts and len(d) < 0.85 * len(df_int)) or len(d) < 100:
        return None

    B = d[["Bx", "By", "Bz"]].values
    V = d[["Vx", "Vy", "Vz"]].values
    n = d["n"].values
    T_eV = d["T_eV"].median() if d["T_eV"].notna().any() else 10.0

    Vmag = np.linalg.norm(V, axis=1)
    V0 = float(np.mean(Vmag))
    V0_vec = np.mean(V, axis=0)
    if (not skip_cuts) and (V0 > 500.0 or V0 < 200.0):
        return None

    Bmag = np.linalg.norm(B, axis=1)
    B0_mag = float(np.mean(Bmag))
    B0_vec = np.mean(B, axis=0)
    n0 = float(np.mean(n))
    Cn = float(np.mean((n - n0) ** 2) / n0**2)
    CB = float(np.mean((Bmag - B0_mag) ** 2) / B0_mag**2)
    CV = float(np.mean((Vmag - V0) ** 2) / V0**2)
    if (not skip_cuts) and (Cn >= 0.15 or CB >= 0.15 or CV >= 0.15):
        return None

    # Alfven units (km/s) using constant mean n0
    conv = 1e-9 / np.sqrt(MU0 * MP * n0 * 1e6) / 1e3
    b = B * conv
    b0 = np.mean(b, axis=0)
    dV = V - V0_vec
    db = b - b0
    zp = dV + db
    zm = dV - db
    Ep = float(np.mean(np.sum(zp**2, axis=1)))
    Em = float(np.mean(np.sum(zm**2, axis=1)))
    Ev = float(np.mean(np.sum(dV**2, axis=1)))
    Eb = float(np.mean(np.sum(db**2, axis=1)))
    sc = (Ep - Em) / (Ep + Em + 1e-30)
    sr = (Ev - Eb) / (Ev + Eb + 1e-30)
    if (not skip_cuts) and abs(sc) <= 0.5:
        return None

    # Mean field vs most probable field angles
    phi0 = float(np.degrees(np.arccos(np.clip(B0_vec[0] / np.linalg.norm(B0_vec), -1, 1))))
    psi0 = float(np.degrees(np.arccos(np.clip(B0_vec[2] / np.linalg.norm(B0_vec), -1, 1))))
    Bm = np.array([
        0.5 * (e[np.argmax(h)] + e[np.argmax(h) + 1])
        for h, e in [np.histogram(B[:, k], bins=25) for k in range(3)]
    ])
    if np.linalg.norm(Bm) < 1e-6:
        return None
    phim = float(np.degrees(np.arccos(np.clip(Bm[0] / np.linalg.norm(Bm), -1, 1))))
    psim = float(np.degrees(np.arccos(np.clip(Bm[2] / np.linalg.norm(Bm), -1, 1))))
    if strict and (abs(phi0 - phim) >= 10.0 or abs(psi0 - psim) >= 10.0):
        return None

    # Normalized histogram of phi (angle between B and GSE x-axis)
    phi_t = np.degrees(np.arccos(np.clip(B[:, 0] / Bmag, -1, 1)))
    h, e = np.histogram(phi_t, bins=np.arange(0, 184, 4))
    centers = 0.5 * (e[:-1] + e[1:])
    hn = h / max(h.max(), 1)
    above = centers[hn >= 0.1]
    if len(above) == 0:
        return None
    dphi_a = float(abs(phi0 - above.min()))
    dphi_b = float(abs(above.max() - phi0))
    dphi_max = max(dphi_a, dphi_b)

    if dphi_max > dphi_sb:
        cls = "SB"
    elif dphi_a < dphi_nsb and dphi_b < dphi_nsb:
        cls = "NSB"
    else:
        cls = "INT"

    # Global sector polarity in GSE: +x points Sunward, so outward radial field has Bx < 0!
    # Check: outward Alfven wave propagates anti-sunward (-x in GSE):
    # If B0_x < 0 (B0 points anti-sunward = outward), outward wave propagates PARALLEL to B0 => dv = -db => z_out = z^- (sigma_out = -1)
    # Wait: check empirically from sign of <dV.db>!
    # In GSE, outward Alfven waves ALWAYS have cross-helicity sign matching anti-sunward propagation:
    # v_ph = +v_A (along B) if B0 points anti-sunward (Bx < 0), so dv = -db => sc < 0 (E^- > E^+)!
    # If B0 points sunward (Bx > 0), anti-sunward is anti-parallel to B0 => dv = +db => sc > 0 (E^+ > E^-)!
    # Verify: sigma_out = +1 if sc > 0 else -1 (Wait: verify agreement with sign(B0_x)!)
    sector_from_B0x = +1.0 if B0_vec[0] > 0 else -1.0  # +1 if B0 points Sunward (+x), -1 if Anti-Sunward (-x)
    sigma_out_global = +1.0 if sc > 0 else -1.0
    # Compute Alfvenicity alpha = sigma_out * <dV.db> / <db^2>
    alpha_eff = float(sigma_out_global * np.mean(np.sum(dV * db, axis=1)) / (Eb + 1e-30))
    # Deflection parameter z = 0.5*(1 - cos(theta_{B,B0}))
    cos_th = np.clip((B @ B0_vec) / (Bmag * np.linalg.norm(B0_vec)), -1, 1)
    z_arr = 0.5 * (1.0 - cos_th)
    # Local sampling angle theta_vB between V0_vec and B(t)
    cos_vB = np.clip((B @ V0_vec) / (Bmag * np.linalg.norm(V0_vec)), -1, 1)
    th_vB = np.degrees(np.arccos(np.abs(cos_vB)))  # folded to [0, 90]

    # Sound speed c_s = sqrt(2*k_B*T_p / m_p) in km/s (approx Te~Tp isothermal)
    cs_kms = float(np.sqrt(2.0 * T_eV * 1.60217663e-19 / MP) / 1e3)
    VA0 = float(B0_mag * conv)
    beta_p = float(2.0 * MU0 * (n0 * 1e6) * (T_eV * 1.60217663e-19) / ((B0_mag * 1e-9) ** 2 + 1e-30))

    return dict(
        cls=cls, V0=V0, V0x=float(V0_vec[0]), n0=n0, B0=B0_mag, VA0=VA0,
        cs=cs_kms, beta_p=beta_p, Cn=Cn, CB=CB, CV=CV,
        sc=sc, sr=sr, alpha=alpha_eff,
        sector_match=(sector_from_B0x == sigma_out_global),
        sigma_out=sigma_out_global,
        phi0=phi0, dphi_a=dphi_a, dphi_b=dphi_b, dphi_max=dphi_max,
        z_mean=float(np.mean(z_arr)), z_frac_025=float(np.mean(z_arr > 0.25)),
        th_vB_mean=float(np.mean(th_vB)),
        Ev=Ev, Eb=Eb,
        df=d, z_arr=z_arr,
    )


def analyze_interval_structure_functions(meta, dt_sec=10, lags_sec=None, r_cuts=(0.1, 0.2, 0.4, 1.0, 999.0), z_crit=0.25):
    """
    Compute comprehensive 3rd-order exact-law estimators & diagnostics on one interval.
    All cascade rates in J kg^-1 s^-1 (= m^2 s^-3). Note 1 km^2 s^-3 / km = 1e3 m^2 s^-3.
    So with velocities in km/s and l in km:
       Y (km^3 s^-3) / l (km) = km^2 s^-3 = 1e6 m^2 s^-3? WAIT! CHECK UNITS CAREFULLY!
       [v] = km/s = 1e3 m/s => [Y] = [v^3] = 1e9 m^3 s^-3.
       [l] = km = 1e3 m => [Y / l] = 1e6 m^2 s^-3 = 1e6 J kg^-1 s^-1!!
       Let's verify against Bourouaine (2026) Section III.1!!
       Bourouaine reports: Y_hat_perp = (-1.6e-3 km^2 s^-3) * l_perp (with l_perp in km)
       => Y_hat_perp / l_perp = -1.6e-3 km^2 s^-3 = -1.6e-3 * 1e6 m^2 s^-3 = -1.6e3 J kg^-1 s^-1
       => eps = -Y_hat_perp / (2 * l_perp) = +0.8e3 J kg^-1 s^-1!
       EXACT UNIT MATCH!! (1 km^2 s^-3 = 1e6 J kg^-1 s^-1!)
    """
    d = meta["df"]
    B = d[["Bx", "By", "Bz"]].values  # nT
    V = d[["Vx", "Vy", "Vz"]].values  # km/s
    n = d["n"].values  # cm^-3
    z_arr = meta["z_arr"]
    N = len(B)

    n0 = meta["n0"]
    conv = 1e-9 / np.sqrt(MU0 * MP * n0 * 1e6) / 1e3  # nT -> km/s
    b_incomp = B * conv  # km/s (incompressible)
    vA_loc = B * 1e-9 / np.sqrt(MU0 * MP * n[:, None] * 1e6) / 1e3  # km/s (compressible local v_A)
    rho_rel = n / n0  # dimensionless rho / rho0
    cs = meta["cs"]
    e_int = (cs**2) * np.log(rho_rel)  # km^2/s^2

    V0_vec = np.mean(V, axis=0)
    V0x = V0_vec[0]  # negative in GSE (solar wind flows in -x)
    # Taylor lag vector: l = -V0x * tau * x_hat (points in +x Sunward since V0x < 0!)
    # Wait: check sign convention of Taylor's hypothesis carefully!
    # Plasma flows with velocity V0 (~ -400 x_hat in GSE).
    # So spacecraft at fixed r_sc samples plasma point x(t) = -V0 * t in plasma frame!
    # Therefore delta_q(t, tau) = q(t + tau) - q(t) = q(x - V0*tau) - q(x),
    # so the spatial lag vector is l = -V0 * tau!
    # Since V0x ~ -400 km/s < 0, l_x = -V0x * tau > 0 (points along +x GSE)!
    # Check Bourouaine (2026) II.4: l = -V_{0x} tau x_hat -> IDENTICAL!
    l_hat_vec = -V0_vec / np.linalg.norm(V0_vec)  # full 3D Taylor unit vector (~ +x_hat)
    l_hat_x = np.array([1.0 if -V0x > 0 else -1.0, 0.0, 0.0])  # Bourouaine's x-only lag unit vector
    V0_mag = float(np.linalg.norm(V0_vec))

    sigma_out_g = meta["sigma_out"]  # +1 if B0x > 0 (sc > 0), -1 if B0x < 0 (sc < 0)

    if lags_sec is None:
        # 18 log-spaced lags from 30s to 3600s (covering Bourouaine's 5 min - 1 hr + smaller inertial scales)
        lags_sec = np.unique(np.round(np.geomspace(max(dt_sec, 30), 3600, 18) / dt_sec).astype(int) * dt_sec)

    # Also compute binned l_perp results matching Bourouaine (2026) (tau in [300s, 3600s])
    # and direct per-lag structure functions for all estimators
    rows = []
    # For matched theta_vB bins: 6 bins in [0, 90] deg
    th_edges = np.array([0.0, 15.0, 30.0, 45.0, 60.0, 75.0, 90.1])
    # Collect lag-averaged quantities in Bourouaine's inertial window [300s, 1800s] (l ~ 1.2e5 - 7e5 km)
    sb_pair_stats = {k: {"sum_Y": 0.0, "sum_Y_orth": 0.0, "sum_Y_col": 0.0, "sum_F1": 0.0, "sum_F2": 0.0,
                         "sum_el": 0.0, "cnt": 0, "th_Y": np.zeros(6), "th_el": np.zeros(6), "th_cnt": np.zeros(6)}
                     for k in ["QQ", "BD", "SS", "ALL"]}

    for tau in lags_sec:
        step = int(round(tau / dt_sec))
        if step <= 0 or step >= N // 2:
            continue
        ell_vec = -V0_vec * tau  # km
        ell_mag = V0_mag * tau   # km

        dV = V[step:] - V[:-step]
        db = b_incomp[step:] - b_incomp[:-step]
        B_mid = 0.5 * (B[step:] + B[:-step])
        B_mid_mag = np.linalg.norm(B_mid, axis=1)
        valid_b = B_mid_mag > 1e-6
        if valid_b.mean() < 0.5:
            continue
        e_B = np.zeros_like(B_mid)
        e_B[valid_b] = B_mid[valid_b] / B_mid_mag[valid_b, None]

        # Global Elsasser increments
        dzp = dV + db
        dzm = dV - db

        # Global sector polarity outward/inward
        if sigma_out_g > 0:
            dz_out_g, dz_in_g = dzp, dzm
        else:
            dz_out_g, dz_in_g = dzm, dzp

        # Local B_l polarity (Bourouaine 2026 Section III.1):
        # In GSE, B_lx < 0 points outward from Sun -> Q_out = Q^-, Q_in = Q^+
        # B_lx > 0 points inward toward Sun -> Q_out = Q^+, Q_in = Q^-
        loc_inward = (B_mid[:, 0] > 0)
        dz_out_loc = np.where(loc_inward[:, None], dzp, dzm)
        dz_in_loc = np.where(loc_inward[:, None], dzm, dzp)

        # Y vectors (km^3 s^-3)
        Y_out_g = dz_in_g * np.sum(dz_out_g**2, axis=1)[:, None]
        Y_in_g = dz_out_g * np.sum(dz_in_g**2, axis=1)[:, None]
        Y_tot_v = 0.5 * (Y_out_g + Y_in_g)

        Y_out_loc = dz_in_loc * np.sum(dz_out_loc**2, axis=1)[:, None]
        Y_in_loc = dz_out_loc * np.sum(dz_in_loc**2, axis=1)[:, None]

        # Theorem 2 exact collinear vs orthogonal decomposition of dz_in_g relative to db
        db_sq = np.sum(db**2, axis=1)
        proj_coeff = np.sum(dz_in_g * db, axis=1) / (db_sq + 1e-30)
        dz_in_col = proj_coeff[:, None] * db
        dz_in_orth = dz_in_g - dz_in_col
        Y_out_col = dz_in_col * np.sum(dz_out_g**2, axis=1)[:, None]
        Y_out_orth = dz_in_orth * np.sum(dz_out_g**2, axis=1)[:, None]
        # Same for Y_in: decompose dz_out_g along db
        proj_out = np.sum(dz_out_g * db, axis=1) / (db_sq + 1e-30)
        dz_out_col = proj_out[:, None] * db
        dz_out_orth = dz_out_g - dz_out_col
        Y_in_col = dz_out_col * np.sum(dz_in_g**2, axis=1)[:, None]
        Y_in_orth = dz_out_orth * np.sum(dz_in_g**2, axis=1)[:, None]
        Y_tot_col = 0.5 * (Y_out_col + Y_in_col)
        Y_tot_orth = 0.5 * (Y_out_orth + Y_in_orth)

        # Magnetic skewness <db_l |db|^2> (signed by -sigma_out_g so steep leading edge > 0 in both sectors!)
        db_l = db @ l_hat_vec
        skew_b = float(np.mean((-sigma_out_g) * db_l * db_sq))
        # Also scale-dependent Alfvenicity alpha(tau) and residual energy sr(tau)
        Ev_tau = float(np.mean(np.sum(dV**2, axis=1)))
        Eb_tau = float(np.mean(db_sq))
        alpha_tau = float(sigma_out_g * np.mean(np.sum(dV * db, axis=1)) / (Eb_tau + 1e-30))
        sr_tau = (Ev_tau - Eb_tau) / (Ev_tau + Eb_tau + 1e-30)

        # Compressible Andres-Sahraoui (2017) flux F1 and F2 (normalized by rho0, units km^3 s^-3)
        dvA = vA_loc[step:] - vA_loc[:-step]
        rhoV = rho_rel[:, None] * V
        rhovA = rho_rel[:, None] * vA_loc
        drhoV = rhoV[step:] - rhoV[:-step]
        drhovA = rhovA[step:] - rhovA[:-step]
        F1_v = (
            (np.sum(drhoV * dV, axis=1) + np.sum(drhovA * dvA, axis=1))[:, None] * dV
            - (np.sum(drhoV * dvA, axis=1) + np.sum(dV * drhovA, axis=1))[:, None] * dvA
        )
        de = e_int[step:] - e_int[:-step]
        drho = rho_rel[step:] - rho_rel[:-step]
        F2_v = (2.0 * de * drho)[:, None] * dV

        # Local cylindrical geometry around B_mid
        # l_par = l . e_B, l_perp_vec = l - l_par * e_B
        l_par = e_B @ ell_vec
        l_perp_vec = ell_vec[None, :] - l_par[:, None] * e_B
        l_perp_mag = np.linalg.norm(l_perp_vec, axis=1)
        sin_th_vB = np.clip(l_perp_mag / ell_mag, 0.0, 1.0)
        th_vB_loc = np.degrees(np.arcsin(sin_th_vB))  # [0, 90] deg
        valid_lp = l_perp_mag > 1e-3 * ell_mag
        e_lperp = np.zeros_like(l_perp_vec)
        e_lperp[valid_lp] = l_perp_vec[valid_lp] / l_perp_mag[valid_lp, None]

        # Transverse parts of Y_tot, Y_out, Y_in relative to local B_mid
        Y_tot_perp = Y_tot_v - np.sum(Y_tot_v * e_B, axis=1)[:, None] * e_B
        Y_out_g_perp = Y_out_g - np.sum(Y_out_g * e_B, axis=1)[:, None] * e_B
        Y_in_g_perp = Y_in_g - np.sum(Y_in_g * e_B, axis=1)[:, None] * e_B
        Y_out_loc_perp = Y_out_loc - np.sum(Y_out_loc * e_B, axis=1)[:, None] * e_B
        Y_in_loc_perp = Y_in_loc - np.sum(Y_in_loc * e_B, axis=1)[:, None] * e_B
        Y_tot_col_perp = Y_tot_col - np.sum(Y_tot_col * e_B, axis=1)[:, None] * e_B
        Y_tot_orth_perp = Y_tot_orth - np.sum(Y_tot_orth * e_B, axis=1)[:, None] * e_B
        F1_perp = F1_v - np.sum(F1_v * e_B, axis=1)[:, None] * e_B
        F2_perp = F2_v - np.sum(F2_v * e_B, axis=1)[:, None] * e_B

        # Bourouaine (2026) transverse-Alfvénic ratio r(t, tau) = |dz_par / dz_perp|
        dz_out_par = np.sum(dz_out_loc * e_B, axis=1)
        dz_out_perp_mag = np.linalg.norm(dz_out_loc - dz_out_par[:, None] * e_B, axis=1)
        dz_in_par = np.sum(dz_in_loc * e_B, axis=1)
        dz_in_perp_mag = np.linalg.norm(dz_in_loc - dz_in_par[:, None] * e_B, axis=1)
        r_out = np.abs(dz_out_par) / (dz_out_perp_mag + 1e-12)
        r_in = np.abs(dz_in_par) / (dz_in_perp_mag + 1e-12)
        r_max = np.maximum(r_out, r_in)

        # Isotropic longitudinal projections (km^3 s^-3)
        Y_tot_L = Y_tot_v @ l_hat_vec
        Y_out_L = Y_out_g @ l_hat_vec
        Y_in_L = Y_in_g @ l_hat_vec
        Y_col_L = Y_tot_col @ l_hat_vec
        Y_orth_L = Y_tot_orth @ l_hat_vec
        F1_L = F1_v @ l_hat_vec
        F2_L = F2_v @ l_hat_vec

        # Cylindrical projections: (a) true lateral normal e_lperp, (b) Bourouaine lag vector l_hat
        Y_tot_cyl_e = np.sum(Y_tot_perp * e_lperp, axis=1)
        Y_out_g_cyl_e = np.sum(Y_out_g_perp * e_lperp, axis=1)
        Y_in_g_cyl_e = np.sum(Y_in_g_perp * e_lperp, axis=1)
        Y_out_loc_cyl_e = np.sum(Y_out_loc_perp * e_lperp, axis=1)
        Y_in_loc_cyl_e = np.sum(Y_in_loc_perp * e_lperp, axis=1)
        Y_tot_col_cyl_e = np.sum(Y_tot_col_perp * e_lperp, axis=1)
        Y_tot_orth_cyl_e = np.sum(Y_tot_orth_perp * e_lperp, axis=1)
        F1_cyl_e = np.sum(F1_perp * e_lperp, axis=1)
        F2_cyl_e = np.sum(F2_perp * e_lperp, axis=1)

        Y_tot_cyl_l = Y_tot_perp @ l_hat_x
        Y_out_loc_cyl_l = Y_out_loc_perp @ l_hat_x
        Y_in_loc_cyl_l = Y_in_loc_perp @ l_hat_x

        row = dict(
            tau=float(tau), ell_km=float(ell_mag),
            l_perp_mean=float(np.mean(l_perp_mag[valid_lp])) if valid_lp.any() else np.nan,
            sin2_th_vB_mean=float(np.mean(sin_th_vB**2)),
            alpha_tau=alpha_tau, sr_tau=sr_tau, skew_b=skew_b,
            # Isotropic PP98 (eps_iso = -3/4 * Y_L / ell * 1e6)
            eps_iso=float(-0.75 * np.mean(Y_tot_L) / ell_mag * 1e6),
            eps_iso_out=float(-0.75 * np.mean(Y_out_L) / ell_mag * 1e6),
            eps_iso_in=float(-0.75 * np.mean(Y_in_L) / ell_mag * 1e6),
            eps_iso_col=float(-0.75 * np.mean(Y_col_L) / ell_mag * 1e6),
            eps_iso_orth=float(-0.75 * np.mean(Y_orth_L) / ell_mag * 1e6),
            eps_iso_F1=float(-0.75 * np.mean(F1_L) / ell_mag * 1e6),
            eps_iso_F2=float(-0.75 * np.mean(F2_L) / ell_mag * 1e6),
            # Expanding-wind KHM proxy: H_exp ~ (V0 / 1AU) * (Ev_tau + Eb_tau)/2 * 1e6 [J/kg/s]
            H_exp_proxy=float((V0_mag / 1.496e8) * 0.5 * (Ev_tau + Eb_tau) * 1e6),
            frac_loc_rev=float(np.mean(loc_inward != (sigma_out_g > 0))),
        )

        # r_cut sweep for perpendicular cylindrical PP98 (eps_perp = -Y_perp / (2 * l_perp) * 1e6)
        for rc in r_cuts:
            tag = "inf" if rc > 100 else f"{rc:.1f}".replace(".", "p")
            m = valid_lp & (r_max <= rc) if rc < 100 else valid_lp
            row[f"frac_r_{tag}"] = float(np.mean(m))
            if np.sum(m) >= 20:
                lp_m = float(np.mean(l_perp_mag[m]))
                row[f"eps_cyl_e_r{tag}"] = float(-0.5 * np.mean(Y_tot_cyl_e[m]) / lp_m * 1e6)
                row[f"eps_cyl_l_r{tag}"] = float(-0.5 * np.mean(Y_tot_cyl_l[m]) / lp_m * 1e6)
                row[f"eps_out_g_r{tag}"] = float(-0.5 * np.mean(Y_out_g_cyl_e[m]) / lp_m * 1e6)
                row[f"eps_in_g_r{tag}"] = float(-0.5 * np.mean(Y_in_g_cyl_e[m]) / lp_m * 1e6)
                row[f"eps_out_loc_r{tag}"] = float(-0.5 * np.mean(Y_out_loc_cyl_e[m]) / lp_m * 1e6)
                row[f"eps_in_loc_r{tag}"] = float(-0.5 * np.mean(Y_in_loc_cyl_e[m]) / lp_m * 1e6)
                row[f"eps_out_loc_l_r{tag}"] = float(-0.5 * np.mean(Y_out_loc_cyl_l[m]) / lp_m * 1e6)
                row[f"eps_in_loc_l_r{tag}"] = float(-0.5 * np.mean(Y_in_loc_cyl_l[m]) / lp_m * 1e6)
                row[f"eps_col_r{tag}"] = float(-0.5 * np.mean(Y_tot_col_cyl_e[m]) / lp_m * 1e6)
                row[f"eps_orth_r{tag}"] = float(-0.5 * np.mean(Y_tot_orth_cyl_e[m]) / lp_m * 1e6)
                row[f"eps_F1_r{tag}"] = float(-0.5 * np.mean(F1_cyl_e[m]) / lp_m * 1e6)
                row[f"eps_F2_r{tag}"] = float(-0.5 * np.mean(F2_cyl_e[m]) / lp_m * 1e6)
                # Also store raw Y_hat_perp for linear-fit slope across l_perp
                row[f"Y_cyl_e_r{tag}"] = float(np.mean(Y_tot_cyl_e[m]))
                row[f"Y_cyl_l_r{tag}"] = float(np.mean(Y_tot_cyl_l[m]))
                row[f"lp_r{tag}"] = lp_m
            else:
                for k in ["eps_cyl_e", "eps_cyl_l", "eps_out_g", "eps_in_g", "eps_out_loc",
                          "eps_in_loc", "eps_out_loc_l", "eps_in_loc_l", "eps_col", "eps_orth",
                          "eps_F1", "eps_F2", "Y_cyl_e", "Y_cyl_l", "lp"]:
                    row[f"{k}_r{tag}"] = np.nan
        rows.append(row)

        # Pair-conditioned spatial decomposition (QQ, BD, SS) & theta_vB bins in inertial window 300s <= tau <= 1800s
        if 250 <= tau <= 1850:
            sb1 = z_arr[:-step] > z_crit
            sb2 = z_arr[step:] > z_crit
            masks = {
                "QQ": valid_lp & (~sb1) & (~sb2),
                "BD": valid_lp & (sb1 ^ sb2),
                "SS": valid_lp & sb1 & sb2,
                "ALL": valid_lp,
            }
            # Pointwise cylindrical local cascade estimate: eps_loc(t, tau) = -0.5 * (Y_perp . e_lperp) / l_perp * 1e6
            eps_loc_all = -0.5 * Y_tot_cyl_e / (l_perp_mag + 1e-30) * 1e6
            eps_loc_col = -0.5 * Y_tot_col_cyl_e / (l_perp_mag + 1e-30) * 1e6
            eps_loc_orth = -0.5 * Y_tot_orth_cyl_e / (l_perp_mag + 1e-30) * 1e6
            eps_loc_F1 = -0.5 * F1_cyl_e / (l_perp_mag + 1e-30) * 1e6
            eps_loc_F2 = -0.5 * F2_cyl_e / (l_perp_mag + 1e-30) * 1e6

            th_bin = np.clip(np.digitize(th_vB_loc, th_edges) - 1, 0, 5)
            for mk, m in masks.items():
                if not np.any(m):
                    continue
                st = sb_pair_stats[mk]
                st["sum_Y"] += float(np.sum(Y_tot_cyl_e[m]))
                st["sum_Y_orth"] += float(np.sum(Y_tot_orth_cyl_e[m]))
                st["sum_Y_col"] += float(np.sum(Y_tot_col_cyl_e[m]))
                st["sum_F1"] += float(np.sum(F1_cyl_e[m]))
                st["sum_F2"] += float(np.sum(F2_cyl_e[m]))
                st["sum_el"] += float(np.sum(l_perp_mag[m]))
                st["cnt"] += int(np.sum(m))
                for b_i in range(6):
                    mb = m & (th_bin == b_i)
                    if np.any(mb):
                        st["th_Y"][b_i] += float(np.sum(Y_tot_cyl_e[mb]))
                        st["th_el"][b_i] += float(np.sum(l_perp_mag[mb]))
                        st["th_cnt"][b_i] += int(np.sum(mb))

    return pd.DataFrame(rows), sb_pair_stats


def block_bootstrap_ci(vals, n_boot=1000, seed=42):
    vals = np.asarray(vals, dtype=float)
    vals = vals[np.isfinite(vals)]
    if len(vals) < 2:
        return (float(np.mean(vals)) if len(vals) else np.nan, np.nan, np.nan, np.nan)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(vals), size=(n_boot, len(vals)))
    means = np.mean(vals[idx], axis=1)
    return (float(np.mean(vals)), float(np.std(means)),
            float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5)))


def main():
    t_start = time.time()
    cand_p = ".tmp/PC-007907/wind_candidates_omni.csv"
    broad_p = ".tmp/PC-007907/wind_broad_candidates.csv"
    df_c = pd.read_csv(cand_p)
    dates_strict = sorted({t[:10].replace("-", "") for t in df_c["t0"]})
    # Also include up to 40 additional high-sc dates from broad screening so we maximize SB & NSB counts
    df_b = pd.read_csv(broad_p)
    df_b["abs_sc"] = df_b["sc"].abs()
    extra_dates = [str(d) for d in df_b.sort_values("abs_sc", ascending=False)["date"].unique()
                   if str(d) not in set(dates_strict)][:55]
    all_dates = sorted(set(dates_strict + extra_dates))
    print(f"Downloading Wind MFI+3DP for {len(all_dates)} unique days (strict={len(dates_strict)}, extra={len(extra_dates)})...")
    avail = download_wind_days(all_dates)
    print(f"Available days: {len(avail)} in {time.time()-t_start:.1f}s")

    # Screen all 8-hr intervals (00-08, 08-16, 16-24 UTC) on actual 10s Wind data
    intervals = []
    for d_str in avail:
        df_day = load_wind_day(d_str, dt_sec=10)
        if df_day is None or len(df_day) < 2000:
            continue
        t0_day = df_day.index[0].floor("D")
        for h0 in [0, 8, 16]:
            t_a = t0_day + pd.Timedelta(hours=h0)
            t_b = t_a + pd.Timedelta(hours=8)
            sub = df_day.loc[(df_day.index >= t_a) & (df_day.index < t_b)]
            if len(sub) < 2400:
                continue
            meta = classify_interval(sub, dphi_sb=40.0, dphi_nsb=30.0, strict=True)
            if meta is not None:
                meta["date"] = d_str
                meta["h0"] = h0
                meta["id"] = f"{d_str}_{h0:02d}h"
                intervals.append(meta)

    print(f"Qualified Wind 10s 8-hr intervals (exact Bourouaine 2026 criteria): {len(intervals)}")
    cls_counts = pd.Series([m["cls"] for m in intervals]).value_counts().to_dict()
    print("Class counts:", cls_counts)

    # Analyze every interval
    per_int_rows = []
    all_sf_dfs = []
    pair_agg = {c: {k: {"sum_Y": 0.0, "sum_Y_orth": 0.0, "sum_Y_col": 0.0, "sum_F1": 0.0, "sum_F2": 0.0,
                        "sum_el": 0.0, "cnt": 0, "th_Y": np.zeros(6), "th_el": np.zeros(6), "th_cnt": np.zeros(6)}
                    for k in ["QQ", "BD", "SS", "ALL"]} for c in ["SB", "NSB", "INT", "MIXED"]}

    for meta in intervals:
        sf_df, pstats = analyze_interval_structure_functions(meta, dt_sec=10)
        sf_df["id"] = meta["id"]
        sf_df["cls"] = meta["cls"]
        all_sf_dfs.append(sf_df)

        # Average over Bourouaine's inertial range (300s <= tau <= 1800s, l_perp ~ 1e5 - 6e5 km)
        ir = sf_df[(sf_df["tau"] >= 280) & (sf_df["tau"] <= 1850)]
        summary = {k: meta[k] for k in ["id", "date", "h0", "cls", "V0", "n0", "B0", "VA0", "cs", "beta_p",
                                        "Cn", "CB", "CV", "sc", "sr", "alpha", "sector_match", "phi0",
                                        "dphi_max", "z_mean", "z_frac_025", "th_vB_mean"]}
        for col in [
            "eps_iso", "eps_iso_out", "eps_iso_in", "eps_iso_col", "eps_iso_orth", "eps_iso_F1", "eps_iso_F2",
            "eps_cyl_e_r0p1", "eps_cyl_e_r0p2", "eps_cyl_e_r0p4", "eps_cyl_e_r1p0", "eps_cyl_e_rinf",
            "eps_cyl_l_r0p2", "eps_cyl_l_rinf",
            "eps_out_g_r0p2", "eps_in_g_r0p2", "eps_out_loc_r0p2", "eps_in_loc_r0p2",
            "eps_out_loc_l_r0p2", "eps_in_loc_l_r0p2",
            "eps_out_g_rinf", "eps_in_g_rinf", "eps_out_loc_rinf", "eps_in_loc_rinf",
            "eps_col_r0p2", "eps_orth_r0p2", "eps_col_rinf", "eps_orth_rinf",
            "eps_F1_r0p2", "eps_F2_r0p2", "eps_F1_rinf", "eps_F2_rinf",
            "frac_r_0p2", "frac_loc_rev", "skew_b", "alpha_tau", "sr_tau", "sin2_th_vB_mean", "H_exp_proxy",
        ]:
            summary[col] = float(ir[col].mean()) if col in ir else np.nan
        per_int_rows.append(summary)

        for target_c in [meta["cls"], "MIXED"]:
            for mk, st in pstats.items():
                dst = pair_agg[target_c][mk]
                for f in ["sum_Y", "sum_Y_orth", "sum_Y_col", "sum_F1", "sum_F2", "sum_el", "cnt"]:
                    dst[f] += st[f]
                for f in ["th_Y", "th_el", "th_cnt"]:
                    dst[f] += st[f]

    df_int = pd.DataFrame(per_int_rows)
    df_int.to_csv(os.path.join(OUT_DIR, "wind_intervals_summary.csv"), index=False)
    df_sf = pd.concat(all_sf_dfs, ignore_index=True)

    # Ensemble-level summary with 1000-resample interval bootstrap 95% CIs
    ensemble = {}
    metrics = [
        "eps_iso", "eps_iso_col", "eps_iso_orth", "eps_iso_F1", "eps_iso_F2",
        "eps_cyl_e_r0p1", "eps_cyl_e_r0p2", "eps_cyl_e_r0p4", "eps_cyl_e_r1p0", "eps_cyl_e_rinf",
        "eps_cyl_l_r0p2", "eps_cyl_l_rinf",
        "eps_out_g_r0p2", "eps_in_g_r0p2", "eps_out_loc_r0p2", "eps_in_loc_r0p2",
        "eps_out_loc_l_r0p2", "eps_in_loc_l_r0p2",
        "eps_out_g_rinf", "eps_in_g_rinf",
        "eps_col_r0p2", "eps_orth_r0p2", "eps_col_rinf", "eps_orth_rinf",
        "eps_F1_r0p2", "eps_F2_r0p2", "eps_F1_rinf", "eps_F2_rinf",
        "frac_r_0p2", "frac_loc_rev", "skew_b", "alpha", "sr", "sc", "z_mean", "th_vB_mean",
        "sin2_th_vB_mean", "H_exp_proxy",
    ]
    for grp in ["NSB", "INT", "SB", "MIXED"]:
        sub = df_int if grp == "MIXED" else df_int[df_int["cls"] == grp]
        gdict = {"n_intervals": int(len(sub))}
        for m in metrics:
            mean, se, lo, hi = block_bootstrap_ci(sub[m].values, n_boot=1000)
            gdict[m] = {"mean": mean, "se": se, "ci95": [lo, hi]}
        # Also compute ensemble-averaged linear slope of Y_hat(l_perp) vs l_perp (Bourouaine's Step 3-4)
        sub_sf = df_sf if grp == "MIXED" else df_sf[df_sf["cls"] == grp]
        ir_sf = sub_sf[(sub_sf["tau"] >= 280) & (sub_sf["tau"] <= 1850)]
        by_tau = ir_sf.groupby("tau")[["lp_r0p2", "Y_cyl_e_r0p2", "Y_cyl_l_r0p2", "lp_rinf", "Y_cyl_e_rinf"]].mean().dropna()
        if len(by_tau) >= 3:
            # Origin-constrained linear fit Y = -2 * eps * l_perp
            for yk, lk, outk in [
                ("Y_cyl_e_r0p2", "lp_r0p2", "slope_eps_cyl_e_r0p2"),
                ("Y_cyl_l_r0p2", "lp_r0p2", "slope_eps_cyl_l_r0p2"),
                ("Y_cyl_e_rinf", "lp_rinf", "slope_eps_cyl_e_rinf"),
            ]:
                x_l = by_tau[lk].values
                y_v = by_tau[yk].values
                slope = float(np.sum(x_l * y_v) / (np.sum(x_l**2) + 1e-30))
                gdict[outk] = float(-0.5 * slope * 1e6)
        ensemble[grp] = gdict

    # Spatial pair decomposition (QQ, BD, SS) & theta_vB-matched comparison
    spatial = {}
    for grp in ["NSB", "INT", "SB", "MIXED"]:
        spatial[grp] = {}
        for mk in ["QQ", "BD", "SS", "ALL"]:
            st = pair_agg[grp][mk]
            el = st["sum_el"]
            eps_tot = float(-0.5 * st["sum_Y"] / el * 1e6) if el > 0 else np.nan
            eps_col = float(-0.5 * st["sum_Y_col"] / el * 1e6) if el > 0 else np.nan
            eps_orth = float(-0.5 * st["sum_Y_orth"] / el * 1e6) if el > 0 else np.nan
            eps_F1 = float(-0.5 * st["sum_F1"] / el * 1e6) if el > 0 else np.nan
            eps_F2 = float(-0.5 * st["sum_F2"] / el * 1e6) if el > 0 else np.nan
            th_eps = [float(-0.5 * st["th_Y"][i] / st["th_el"][i] * 1e6) if st["th_el"][i] > 0 else np.nan for i in range(6)]
            th_frac = (st["th_cnt"] / max(st["cnt"], 1)).tolist()
            spatial[grp][mk] = dict(
                cnt=int(st["cnt"]), eps_tot=eps_tot, eps_col=eps_col, eps_orth=eps_orth,
                eps_F1=eps_F1, eps_F2=eps_F2, th_eps=th_eps, th_cnt=st["th_cnt"].astype(int).tolist(),
                th_frac=th_frac,
            )

    # Matched theta_vB comparison: reweight SB_ALL / BD / SS to QQ's theta_vB distribution (and vice versa)
    ref_w = np.array(spatial["MIXED"]["QQ"]["th_cnt"], dtype=float)
    ref_w = ref_w / max(ref_w.sum(), 1.0)
    matched_th = {}
    for mk in ["QQ", "BD", "SS"]:
        te = np.array(spatial["MIXED"][mk]["th_eps"], dtype=float)
        ok = np.isfinite(te) & (np.array(spatial["MIXED"][mk]["th_cnt"]) >= 50)
        matched_th[mk] = float(np.sum(ref_w[ok] * te[ok]) / np.sum(ref_w[ok])) if ok.any() else np.nan

    # Cadence convergence test (3s vs 10s vs 30s) on identical 12 SB + 7 NSB intervals (including eps_res & eps_noncol!)
    conv_cadence = {}
    sb_ids = df_int[df_int["cls"] == "SB"].head(12)[["date", "h0"]].values.tolist()
    nsb_ids = df_int[df_int["cls"] == "NSB"].head(12)[["date", "h0"]].values.tolist()
    for dt_test in [3, 10, 30]:
        res_c = {}
        for cname, id_list in [("SB", sb_ids), ("NSB", nsb_ids)]:
            cols_c = ["eps_cyl_e_r0p2", "eps_cyl_e_rinf", "eps_iso", "eps_col_r0p2", "eps_orth_r0p2", "eps_col_rinf", "eps_orth_rinf"]
            vals_c = {k: [] for k in cols_c}
            for d_str, h0 in id_list:
                dfd = load_wind_day(str(int(d_str)), dt_sec=dt_test)
                if dfd is None: continue
                t0d = dfd.index[0].floor("D") + pd.Timedelta(hours=int(h0))
                sub = dfd.loc[(dfd.index >= t0d) & (dfd.index < t0d + pd.Timedelta(hours=8))]
                m = classify_interval(sub, strict=False, skip_cuts=True)
                if m is None: continue
                sfd, _ = analyze_interval_structure_functions(m, dt_sec=dt_test)
                ir = sfd[(sfd["tau"] >= 280) & (sfd["tau"] <= 1850)]
                for k in cols_c:
                    vals_c[k].append(float(ir[k].mean()))
            res_c[cname] = dict(
                n=len(vals_c["eps_cyl_e_rinf"]),
                **{k: float(np.nanmean(vals_c[k])) if vals_c[k] else np.nan for k in cols_c},
            )
        conv_cadence[f"dt_{dt_test}s"] = res_c

    # Interval-length convergence test (both 4h halves vs full 8h on IDENTICAL 12 SB + 7 NSB intervals!)
    conv_len = {}
    cols_l = ["eps_cyl_e_r0p2", "eps_cyl_e_rinf", "eps_col_rinf", "eps_orth_rinf"]
    for dur_h in [4, 8]:
        res_l = {}
        for cname, id_list in [("SB", sb_ids), ("NSB", nsb_ids)]:
            vals_l = {k: [] for k in cols_l}
            n_halves = 0
            for d_str, h0 in id_list:
                dfd = load_wind_day(str(int(d_str)), dt_sec=10)
                if dfd is None: continue
                t0d = dfd.index[0].floor("D") + pd.Timedelta(hours=int(h0))
                offsets = [0, 4] if dur_h == 4 else [0]
                per_int_vals = {k: [] for k in cols_l}
                for off in offsets:
                    sub = dfd.loc[(dfd.index >= t0d + pd.Timedelta(hours=off)) & (dfd.index < t0d + pd.Timedelta(hours=off + dur_h))]
                    m = classify_interval(sub, strict=False, skip_cuts=True)
                    if m is None: continue
                    sfd, _ = analyze_interval_structure_functions(m, dt_sec=10)
                    ir = sfd[(sfd["tau"] >= 280) & (sfd["tau"] <= 1850)]
                    n_halves += 1
                    for k in cols_l:
                        per_int_vals[k].append(float(ir[k].mean()))
                if per_int_vals["eps_cyl_e_rinf"]:
                    for k in cols_l:
                        vals_l[k].append(float(np.nanmean(per_int_vals[k])))
            res_l[cname] = dict(
                n_intervals=len(vals_l["eps_cyl_e_rinf"]),
                n_segments=n_halves,
                **{k: float(np.nanmean(vals_l[k])) if vals_l[k] else np.nan for k in cols_l},
            )
        conv_len[f"dur_{dur_h}h"] = res_l

    out = dict(
        cls_counts=cls_counts,
        ensemble=ensemble,
        spatial_pair_decomp=spatial,
        matched_theta_vB_MIXED=matched_th,
        convergence_cadence=conv_cadence,
        convergence_duration=conv_len,
        elapsed_sec=round(time.time() - t_start, 1),
    )
    with open(os.path.join(OUT_DIR, "wind_results.json"), "w") as f:
        json.dump(out, f, indent=2)

    print(f"\nDONE in {out['elapsed_sec']}s! Headline Wind 1 au results (J kg^-1 s^-1):")
    for grp in ["NSB", "INT", "SB", "MIXED"]:
        g = ensemble[grp]
        print(f"=== {grp} (N={g['n_intervals']}) ===")
        for k in ["eps_iso", "eps_cyl_e_r0p2", "eps_cyl_l_r0p2", "eps_cyl_e_rinf",
                  "eps_out_g_r0p2", "eps_in_g_r0p2", "eps_out_loc_r0p2", "eps_in_loc_r0p2",
                  "eps_col_r0p2", "eps_orth_r0p2", "eps_col_rinf", "eps_orth_rinf",
                  "eps_F1_rinf", "eps_F2_rinf", "skew_b", "alpha", "sr", "H_exp_proxy"]:
            v = g[k]
            print(f"  {k:20s}: {v['mean']:+9.1f} +/- {v['se']:6.1f}  95%CI=[{v['ci95'][0]:+9.1f}, {v['ci95'][1]:+9.1f}]")
        if "slope_eps_cyl_e_r0p2" in g:
            print(f"  SLOPE cyl_e_r0p2={g['slope_eps_cyl_e_r0p2']:+.1f}, cyl_l_r0p2={g['slope_eps_cyl_l_r0p2']:+.1f}, cyl_e_rinf={g['slope_eps_cyl_e_rinf']:+.1f}")
    print("\nSpatial pair decomp (MIXED):", {k: {kk: round(v[kk], 1) if isinstance(v[kk], float) else v[kk] for kk in ["cnt", "eps_tot", "eps_col", "eps_orth", "eps_F1", "eps_F2"]} for k, v in spatial["MIXED"].items()})
    print("Matched theta_vB (QQ weights):", matched_th)
    print("Cadence convergence:", conv_cadence)
    print("Duration convergence:", conv_len)


if __name__ == "__main__":
    main()
