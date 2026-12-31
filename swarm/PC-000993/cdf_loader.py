#!/usr/bin/env python3
"""
Shared SPDF CDF loader & exact gyrotropic nonlinear MHD energy-flux engine for PC-000993.

Loads live NASA SPDF Level-2/Level-3 CDFs for Parker Solar Probe (SPAN-i protons/alphas,
FIELDS MAG 1-min & 4-Sa/cyc, FIELDS SQTN) and Solar Orbiter (SWA-PAS 4s moments & P_RTN
tensor, MAG 1-min, SWA-HIS 10-min composition), plus COHO1HR ephemeris (r, HGI lat/lon).
"""
import glob
import os
import sys
from datetime import datetime, timedelta

import numpy as np
import pandas as pd

# Ensure local cdflib is importable (supports both --target=./.local and --user layouts)
for _p in (
    os.path.abspath(".local"),
    os.path.abspath("../.local"),
    os.path.abspath(".local/lib/python3.10/site-packages"),
    os.path.abspath("../.local/lib/python3.10/site-packages"),
    os.path.abspath(".local/lib/python3.11/site-packages"),
    os.path.abspath(".local/lib/python3.12/site-packages"),
):
    if os.path.isdir(_p) and _p not in sys.path:
        sys.path.insert(0, _p)
import cdflib  # noqa: E402

# Physical constants (SI)
MP = 1.67262192369e-27     # kg
ME = 9.1093837015e-31      # kg
M_ALPHA = 6.6446573357e-27 # kg (He-4 nucleus = 3.9726 * MP)
M_PE = MP + ME             # proton + electron pair mass
KB = 1.380649e-23          # J/K
EV = 1.602176634e-19       # J/eV
MU0 = 4.0e-7 * np.pi       # H/m
GMSUN = 1.3271244e20       # m^3/s^2
RSUN = 6.957e8             # m
AU_M = 1.495978707e11      # m
RS_PER_AU = AU_M / RSUN    # 215.032
OMEGA_SID_DEG_HR = 360.0 / (25.38 * 24.0)  # deg/hr sidereal solar rotation

CDF_DATA_DIR = os.environ.get("PC993_DATA_DIR", "data")
CDF_ROOT = os.path.join(CDF_DATA_DIR, "cdfs")
COHO_ROOT = CDF_DATA_DIR


def epoch_to_unix_sec(epoch_arr):
    """Convert CDF_EPOCH or CDF_TIME_TT2000 array to float64 Unix seconds (exact & fast)."""
    e = np.asarray(epoch_arr)
    if len(e) < 3:
        return np.asarray(cdflib.cdfepoch.unixtime(e), dtype=np.float64)
    # Fast exact linear conversion anchored on endpoints (sub-microsecond accurate within any leap-second-free day)
    u0, u1 = cdflib.cdfepoch.unixtime(np.array([e[0], e[-1]]))
    de = float(e[-1] - e[0])
    if de != 0.0 and np.isfinite(u0) and np.isfinite(u1):
        scale = (u1 - u0) / de
        # Verify exactness against midpoint (guards against any leap second inside file)
        mid = len(e) // 2
        u_mid_ref = float(np.atleast_1d(cdflib.cdfepoch.unixtime(np.array([e[mid]])))[0])
        u_mid_est = u0 + float(e[mid] - e[0]) * scale
        if abs(u_mid_est - u_mid_ref) < 1e-3:
            return u0 + (e - e[0]).astype(np.float64) * scale
    return np.asarray(cdflib.cdfepoch.unixtime(e), dtype=np.float64)


def load_ephemeris(sc="psp", years=(2020, 2021, 2022, 2023, 2024, 2025)):
    """Load hourly spacecraft ephemeris (unix_sec, r_Rs, lat_deg, hgi_lon_deg) from COHO1HR ASCII."""
    rows = []
    for y in years:
        fn = os.path.join(COHO_ROOT, f"{sc}_merged_hr{y}.txt")
        if os.path.exists(fn):
            rows.append(np.loadtxt(fn))
    a = np.vstack(rows)
    yr, doy, hr = a[:, 0].astype(int), a[:, 1].astype(int), a[:, 2].astype(int)
    t_unix = np.array([
        (datetime(int(y), 1, 1) + timedelta(days=int(d) - 1, hours=int(h)) - datetime(1970, 1, 1)).total_seconds()
        for y, d, h in zip(yr, doy, hr)
    ], dtype=np.float64)
    r_au = np.where(a[:, 3] < 900, a[:, 3], np.nan)
    lat = np.where(a[:, 4] < 9000, a[:, 4], np.nan)
    lon = np.where(a[:, 5] < 9000, a[:, 5], np.nan)
    return {
        "t": t_unix,
        "r_Rs": r_au * RS_PER_AU,
        "lat": lat,
        "hgi_lon": lon,
    }


def interp_ephemeris(t_sec, eph):
    """Interpolate r_Rs, lat, hgi_lon (handling 360-deg wrap) to t_sec."""
    r_Rs = np.interp(t_sec, eph["t"], eph["r_Rs"])
    lat = np.interp(t_sec, eph["t"], eph["lat"])
    rad = np.deg2rad(eph["hgi_lon"])
    lon = np.rad2deg(np.arctan2(np.interp(t_sec, eph["t"], np.sin(rad)),
                                np.interp(t_sec, eph["t"], np.cos(rad)))) % 360.0
    return r_Rs, lat, lon


def _find_cdf(subdir, ymd):
    hits = sorted(glob.glob(os.path.join(CDF_ROOT, subdir, f"*_{ymd}_*.cdf")))
    return hits[-1] if hits else None


def load_psp_day(ymd, use_mag4=False, eph=None):
    """
    Load one day of PSP high-cadence merged data (SPAN-i protons + FIELDS MAG + SQTN).
    Returns dict of 1D/2D arrays on valid SPAN-i timestamps, or None if unavailable.
    """
    f_spi = _find_cdf("psp_spi", ymd)
    f_mag = _find_cdf("psp_mag4", ymd) if use_mag4 else None
    mag_src = "mag4" if f_mag else "mag1m"
    if f_mag is None:
        f_mag = _find_cdf("psp_mag1m", ymd)
    if f_spi is None or f_mag is None:
        return None

    c_spi = cdflib.CDF(f_spi)
    t_spi = epoch_to_unix_sec(c_spi.varget("Epoch"))
    dens_spi = np.asarray(c_spi.varget("DENS"), dtype=np.float64)         # cm^-3
    vel = np.asarray(c_spi.varget("VEL_RTN_SUN"), dtype=np.float64)       # km/s
    temp = np.asarray(c_spi.varget("TEMP"), dtype=np.float64)             # eV
    tt = np.asarray(c_spi.varget("T_TENSOR_INST"), dtype=np.float64)      # eV [xx,yy,zz,xy,xz,yz]
    b_inst = np.asarray(c_spi.varget("MAGF_INST"), dtype=np.float64)      # nT
    r_km = np.asarray(c_spi.varget("SUN_DIST"), dtype=np.float64)         # km
    v_sc = np.asarray(c_spi.varget("SC_VEL_RTN_SUN"), dtype=np.float64)   # km/s
    qf = np.asarray(c_spi.varget("QUALITY_FLAG"), dtype=np.uint32)

    # Filter bad quality flag bits: bit 0 (overflow), bit 3 (spoiler), bit 10 (bad energy table), bit 11 (MCP test)
    bad_bits = (1 << 0) | (1 << 3) | (1 << 10) | (1 << 11)
    good_qf = (qf & bad_bits) == 0

    # Load FIELDS MAG RTN
    c_mag = cdflib.CDF(f_mag)
    if mag_src == "mag4":
        t_mag = epoch_to_unix_sec(c_mag.varget("epoch_mag_RTN_4_Sa_per_Cyc"))
        B_mag = np.asarray(c_mag.varget("psp_fld_l2_mag_RTN_4_Sa_per_Cyc"), dtype=np.float64)
    else:
        t_mag = epoch_to_unix_sec(c_mag.varget("epoch_mag_RTN_1min"))
        B_mag = np.asarray(c_mag.varget("psp_fld_l2_mag_RTN_1min"), dtype=np.float64)

    ok_m = np.all(np.isfinite(B_mag), axis=1) & (np.abs(B_mag[:, 0]) < 1e5)
    if ok_m.sum() < 10:
        return None
    t_mag, B_mag = t_mag[ok_m], B_mag[ok_m]
    # Interpolate B_RTN onto SPAN-i cadence (requiring nearest mag sample within 90 s)
    B_rtn = np.column_stack([np.interp(t_spi, t_mag, B_mag[:, i]) for i in range(3)])
    idx_m = np.clip(np.searchsorted(t_mag, t_spi), 1, len(t_mag) - 1)
    dt_m = np.minimum(np.abs(t_spi - t_mag[idx_m]), np.abs(t_spi - t_mag[idx_m - 1]))
    mag_near = dt_m <= 90.0

    # Load SQTN (electron_density cm^-3, electron_core_temperature eV) if present
    f_sqtn = _find_cdf("psp_sqtn", ymd)
    ne_qtn = np.full(len(t_spi), np.nan)
    Te_qtn = np.full(len(t_spi), np.nan)
    has_sqtn = False
    if f_sqtn is not None:
        c_q = cdflib.CDF(f_sqtn)
        t_q = epoch_to_unix_sec(c_q.varget("Epoch"))
        nq = np.asarray(c_q.varget("electron_density"), dtype=np.float64)
        tq = np.asarray(c_q.varget("electron_core_temperature"), dtype=np.float64)
        ok_n = np.isfinite(nq) & (nq > 1.0) & (nq < 1e6)
        ok_t = np.isfinite(tq) & (tq > 1.0) & (tq < 500.0)
        if ok_n.sum() > 10:
            idx_q = np.clip(np.searchsorted(t_q[ok_n], t_spi), 1, ok_n.sum() - 1)
            dt_q = np.minimum(np.abs(t_spi - t_q[ok_n][idx_q]), np.abs(t_spi - t_q[ok_n][idx_q - 1]))
            ne_qtn = np.where(dt_q <= 180.0, np.interp(t_spi, t_q[ok_n], nq[ok_n]), np.nan)
            has_sqtn = True
        if ok_t.sum() > 10:
            idx_t = np.clip(np.searchsorted(t_q[ok_t], t_spi), 1, ok_t.sum() - 1)
            dt_t = np.minimum(np.abs(t_spi - t_q[ok_t][idx_t]), np.abs(t_spi - t_q[ok_t][idx_t - 1]))
            Te_qtn = np.where(dt_t <= 180.0, np.interp(t_spi, t_q[ok_t], tq[ok_t]), np.nan)

    # Compute gyrotropic Tpar, Tperp in SPAN-i instrument frame using MAGF_INST
    b_norm = np.linalg.norm(b_inst, axis=1)
    bh = np.where(b_norm[:, None] > 0.1, b_inst / np.maximum(b_norm[:, None], 1e-12), np.nan)
    Tpar = (tt[:, 0] * bh[:, 0]**2 + tt[:, 1] * bh[:, 1]**2 + tt[:, 2] * bh[:, 2]**2
            + 2.0 * (tt[:, 3] * bh[:, 0] * bh[:, 1] + tt[:, 4] * bh[:, 0] * bh[:, 2] + tt[:, 5] * bh[:, 1] * bh[:, 2]))
    Tperp = 0.5 * (tt[:, 0] + tt[:, 1] + tt[:, 2] - Tpar)
    Tp_dak = (tt[:, 0] + tt[:, 1] + 0.5 * tt[:, 2]) / 3.0  # Dakeyo+26 Eq. (A1)

    # SPAN-i daily median density filter (Dakeyo+26 App. A.1: reject < 10% daily avg FOV truncation)
    valid_d = dens_spi[np.isfinite(dens_spi) & (dens_spi > 0)]
    d_floor = 0.10 * np.median(valid_d) if len(valid_d) > 20 else 1.0

    # Absolute plasma density: use QTN electron density when available (adjusted for ~3% He: n_e ~ 1.06 n_p,
    # or max(n_spi, n_qtn) following Dakeyo+26 Fig. 1 caption; keep BOTH so we can test sensitivity!)
    n_use = np.where(np.isfinite(ne_qtn), np.maximum(ne_qtn, dens_spi), dens_spi)
    # Reject severe SPAN-i FOV drop if QTN shows density > 5x SPAN-i partial density
    fov_ok = (dens_spi >= d_floor) & np.where(np.isfinite(ne_qtn), dens_spi >= 0.15 * ne_qtn, True)

    ok = (
        good_qf & mag_near & fov_ok
        & np.all(np.isfinite(vel), axis=1)
        & (vel[:, 0] > 80.0) & (vel[:, 0] < 900.0)
        & np.isfinite(n_use) & (n_use > 2.0) & (n_use < 5e5)
        & np.isfinite(temp) & (temp > 1.0) & (temp < 2000.0)
        & np.isfinite(Tpar) & (Tpar > 0.5) & (Tpar < 3000.0)
        & np.isfinite(Tperp) & (Tperp > 0.5) & (Tperp < 3000.0)
        & np.all(np.isfinite(B_rtn), axis=1) & (np.linalg.norm(B_rtn, axis=1) > 1.0)
    )
    if ok.sum() < 20:
        return None

    r_Rs = r_km[ok] / (RSUN / 1e3)
    lat = np.full(ok.sum(), np.nan)
    hgi_lon = np.full(ok.sum(), np.nan)
    if eph is not None:
        _, lat, hgi_lon = interp_ephemeris(t_spi[ok], eph)

    # Optional SPAN-i alpha moments (including gyrotropic Tpar_alpha, Tperp_alpha) if file exists
    n_alpha = np.full(ok.sum(), np.nan)
    v_alpha = np.full((ok.sum(), 3), np.nan)
    T_alpha = np.full(ok.sum(), np.nan)
    Tpar_alpha = np.full(ok.sum(), np.nan)
    Tperp_alpha = np.full(ok.sum(), np.nan)
    f_spia = _find_cdf("psp_spia", ymd)
    if f_spia is not None:
        ca = cdflib.CDF(f_spia)
        ta = epoch_to_unix_sec(ca.varget("Epoch"))
        da = np.asarray(ca.varget("DENS"), dtype=np.float64)
        va = np.asarray(ca.varget("VEL_RTN_SUN"), dtype=np.float64)
        Ta = np.asarray(ca.varget("TEMP"), dtype=np.float64)
        qfa = np.asarray(ca.varget("QUALITY_FLAG"), dtype=np.uint32)
        tta = np.asarray(ca.varget("T_TENSOR_INST"), dtype=np.float64)
        ba_inst = np.asarray(ca.varget("MAGF_INST"), dtype=np.float64)
        ba_norm = np.linalg.norm(ba_inst, axis=1)
        bha = np.where(ba_norm[:, None] > 0.1, ba_inst / np.maximum(ba_norm[:, None], 1e-12), np.nan)
        Tpar_a_raw = (tta[:, 0] * bha[:, 0]**2 + tta[:, 1] * bha[:, 1]**2 + tta[:, 2] * bha[:, 2]**2
                      + 2.0 * (tta[:, 3] * bha[:, 0] * bha[:, 1] + tta[:, 4] * bha[:, 0] * bha[:, 2] + tta[:, 5] * bha[:, 1] * bha[:, 2]))
        Tperp_a_raw = 0.5 * (tta[:, 0] + tta[:, 1] + tta[:, 2] - Tpar_a_raw)
        good_qfa = (qfa & bad_bits) == 0
        oka = (good_qfa & np.isfinite(da) & (da > 0.01) & (da < 5e4)
               & np.all(np.isfinite(va), axis=1) & (va[:, 0] > 80.0) & (va[:, 0] < 1200.0)
               & np.isfinite(Ta) & (Ta > 5.0) & (Ta < 2e4))
        if oka.sum() > 20:
            t_ok = t_spi[ok]
            idx_a = np.clip(np.searchsorted(ta[oka], t_ok), 1, oka.sum() - 1)
            dt_a = np.minimum(np.abs(t_ok - ta[oka][idx_a]), np.abs(t_ok - ta[oka][idx_a - 1]))
            near_a = dt_a <= 120.0
            n_alpha = np.where(near_a, np.interp(t_ok, ta[oka], da[oka]), np.nan)
            v_alpha = np.where(near_a[:, None], np.column_stack([np.interp(t_ok, ta[oka], va[oka, i]) for i in range(3)]), np.nan)
            T_alpha = np.where(near_a, np.interp(t_ok, ta[oka], Ta[oka]), np.nan)
            ok_ta = oka & np.isfinite(Tpar_a_raw) & (Tpar_a_raw > 1.0) & (Tpar_a_raw < 3e4) & np.isfinite(Tperp_a_raw) & (Tperp_a_raw > 1.0) & (Tperp_a_raw < 3e4)
            if ok_ta.sum() > 20:
                Tpar_alpha = np.where(near_a, np.interp(t_ok, ta[ok_ta], Tpar_a_raw[ok_ta]), T_alpha)
                Tperp_alpha = np.where(near_a, np.interp(t_ok, ta[ok_ta], Tperp_a_raw[ok_ta]), T_alpha)
            else:
                Tpar_alpha = T_alpha.copy()
                Tperp_alpha = T_alpha.copy()

    return {
        "sc": "PSP",
        "ymd": ymd,
        "mag_src": mag_src,
        "has_sqtn": has_sqtn,
        "t": t_spi[ok],
        "r_Rs": r_Rs,
        "lat": lat,
        "hgi_lon": hgi_lon,
        "n_cm3": n_use[ok],
        "n_spi_cm3": dens_spi[ok],
        "n_qtn_cm3": ne_qtn[ok],
        "V_kms": vel[ok],
        "V_sc_kms": v_sc[ok],
        "B_nT": B_rtn[ok],
        "Tp_eV": temp[ok],
        "Tp_dak_eV": Tp_dak[ok],
        "Tpar_eV": Tpar[ok],
        "Tperp_eV": Tperp[ok],
        "Te_eV": Te_qtn[ok],
        "n_alpha_cm3": n_alpha,
        "V_alpha_kms": v_alpha,
        "T_alpha_eV": T_alpha,
        "Tpar_alpha_eV": Tpar_alpha,
        "Tperp_alpha_eV": Tperp_alpha,
    }


def load_solo_day(ymd, eph):
    """Load one day of Solar Orbiter high-cadence merged data (SWA-PAS 4s + MAG 1m + optional HIS)."""
    f_pas = _find_cdf("solo_pas", ymd)
    f_mag = _find_cdf("solo_mag1m", ymd)
    if f_pas is None or f_mag is None:
        return None

    cp = cdflib.CDF(f_pas)
    t_p = epoch_to_unix_sec(cp.varget("Epoch"))
    N = np.asarray(cp.varget("N"), dtype=np.float64)             # cm^-3
    V = np.asarray(cp.varget("V_RTN"), dtype=np.float64)         # km/s
    T = np.asarray(cp.varget("T"), dtype=np.float64)             # eV
    P = np.asarray(cp.varget("P_RTN"), dtype=np.float64)         # J cm^-3 [RR,TT,NN,RT,RN,TN]
    qf = np.asarray(cp.varget("quality_factor"), dtype=np.float64)

    cm = cdflib.CDF(f_mag)
    t_m = epoch_to_unix_sec(cm.varget("EPOCH"))
    B = np.asarray(cm.varget("B_RTN"), dtype=np.float64)
    ok_m = np.all(np.isfinite(B), axis=1) & (np.abs(B[:, 0]) < 1e4)
    if ok_m.sum() < 10:
        return None
    t_m, B = t_m[ok_m], B[ok_m]
    B_rtn = np.column_stack([np.interp(t_p, t_m, B[:, i]) for i in range(3)])
    idx_m = np.clip(np.searchsorted(t_m, t_p), 1, len(t_m) - 1)
    dt_m = np.minimum(np.abs(t_p - t_m[idx_m]), np.abs(t_p - t_m[idx_m - 1]))
    mag_near = dt_m <= 120.0

    b_norm = np.linalg.norm(B_rtn, axis=1)
    bh = np.where(b_norm[:, None] > 0.1, B_rtn / np.maximum(b_norm[:, None], 1e-12), np.nan)
    Ppar = (P[:, 0] * bh[:, 0]**2 + P[:, 1] * bh[:, 1]**2 + P[:, 2] * bh[:, 2]**2
            + 2.0 * (P[:, 3] * bh[:, 0] * bh[:, 1] + P[:, 4] * bh[:, 0] * bh[:, 2] + P[:, 5] * bh[:, 1] * bh[:, 2]))
    Pperp = 0.5 * (P[:, 0] + P[:, 1] + P[:, 2] - Ppar)
    Tpar = np.where(N > 0.01, Ppar / (N * EV), np.nan)
    Tperp = np.where(N > 0.01, Pperp / (N * EV), np.nan)

    ok = (
        mag_near & (qf < 0.2)
        & np.isfinite(N) & (N > 0.1) & (N < 1000.0)
        & np.all(np.isfinite(V), axis=1) & (V[:, 0] > 150.0) & (V[:, 0] < 900.0)
        & np.isfinite(T) & (T > 0.5) & (T < 1000.0)
        & np.isfinite(Tpar) & (Tpar > 0.2) & (Tpar < 1500.0)
        & np.isfinite(Tperp) & (Tperp > 0.2) & (Tperp < 1500.0)
        & np.all(np.isfinite(B_rtn), axis=1) & (b_norm > 0.2)
    )
    if ok.sum() < 20:
        return None

    r_Rs, lat, hgi_lon = interp_ephemeris(t_p[ok], eph)

    # Optional SWA-HIS 10-min heavy ion composition (O7+/O6+, Fe/O)
    o7o6 = np.full(ok.sum(), np.nan)
    feo = np.full(ok.sum(), np.nan)
    f_his = _find_cdf("solo_his", ymd)
    if f_his is not None:
        ch = cdflib.CDF(f_his)
        th = epoch_to_unix_sec(ch.varget("EPOCH"))
        r76 = np.asarray(ch.varget("O7_O6_RATIO"), dtype=np.float64)
        q76 = np.asarray(ch.varget("O7_O6_RATIO_QF"), dtype=np.int32)
        rfe = np.asarray(ch.varget("FE_O_ABUN"), dtype=np.float64)
        qfe = np.asarray(ch.varget("FE_O_ABUN_QF"), dtype=np.int32)
        ok76 = np.isfinite(r76) & (r76 > 0) & (r76 < 5.0) & (q76 == 0)
        okfe = np.isfinite(rfe) & (rfe > 0) & (rfe < 5.0) & (qfe == 0)
        t_ok = t_p[ok]
        if ok76.sum() > 2:
            o7o6 = np.interp(t_ok, th[ok76], r76[ok76])
        if okfe.sum() > 2:
            feo = np.interp(t_ok, th[okfe], rfe[okfe])

    return {
        "sc": "SolO",
        "ymd": ymd,
        "mag_src": "mag1m",
        "has_sqtn": False,
        "t": t_p[ok],
        "r_Rs": r_Rs,
        "lat": lat,
        "hgi_lon": hgi_lon,
        "n_cm3": N[ok],
        "V_kms": V[ok],
        "B_nT": B_rtn[ok],
        "Tp_eV": T[ok],
        "Tp_dak_eV": T[ok],
        "Tpar_eV": Tpar[ok],
        "Tperp_eV": Tperp[ok],
        "Te_eV": np.full(ok.sum(), np.nan),
        "o7o6": o7o6,
        "feo": feo,
    }


def compute_window_budget(n_cm3, V_kms, B_nT, Tp_eV, Tpar_eV, Tperp_eV, Te_eV, r_Rs,
                          gamma_e=1.28, use_dakeyo_tzz=False, Tp_dak_eV=None):
    """
    Compute ALL exact nonlinear gyrotropic energy-flux terms AND Dakeyo+26 truncated terms
    over a single time window (arbitrary cadence & duration).

    Returns dict of specific energies (eV per proton-electron pair), turbulence diagnostics,
    and exact omitted nonlinear residual components.
    """
    n = n_cm3 * 1e6                      # m^-3
    rho = M_PE * n                       # kg m^-3
    V = V_kms * 1e3                      # m/s
    B = B_nT * 1e-9                      # T
    vR = V[:, 0]
    Bmag = np.linalg.norm(B, axis=1)
    bh = B / np.maximum(Bmag[:, None], 1e-30)
    r_m = r_Rs * RSUN

    # Exact instantaneous particle flux n * vR (m^-2 s^-1)
    nvR = n * vR
    mean_nvR = np.mean(nvR)
    mean_n = np.mean(n)
    r_mean = np.mean(r_Rs)

    # 1. EXACT POINT-BY-POINT FLUXES (W m^-2) -> Favre specific energies (eV)
    v_sq = np.sum(V**2, axis=1)
    K_R_inst = 0.5 * rho * v_sq * vR
    v_dot_B = np.sum(V * B, axis=1)
    S_R_inst = (Bmag**2 * vR - v_dot_B * B[:, 0]) / MU0

    # CGL proton enthalpy flux: (1/2 Ppar + 2 Pperp)*vR + (Ppar - Pperp)*(v.b_hat)*b_hat_R
    v_dot_bh = np.sum(V * bh, axis=1)
    Tpar_J = Tpar_eV * EV
    Tperp_J = Tperp_eV * EV
    Tp_use_eV = Tp_dak_eV if (use_dakeyo_tzz and Tp_dak_eV is not None) else Tp_eV
    Tp_J = Tp_use_eV * EV
    Te_J = Te_eV * EV

    U_Hp_cgl_inst = n * ((0.5 * Tpar_J + 2.0 * Tperp_J) * vR + (Tpar_J - Tperp_J) * v_dot_bh * bh[:, 0])
    U_Hp_iso_inst = 2.5 * n * Tp_J * vR
    U_He_ideal_inst = 2.5 * n * Te_J * vR
    c_poly_e = gamma_e / (gamma_e - 1.0)
    U_He_full_inst = c_poly_e * n * Te_J * vR
    U_G_inst = -rho * (GMSUN / r_m) * vR

    # Favre-weighted specific energies (eV)
    Ek_exact = np.mean(K_R_inst) / (mean_nvR * EV)
    ES_exact = np.mean(S_R_inst) / (mean_nvR * EV)
    EHp_cgl = np.mean(U_Hp_cgl_inst) / (mean_nvR * EV)
    EHp_iso = np.mean(U_Hp_iso_inst) / (mean_nvR * EV)
    EHe_ideal = np.mean(U_He_ideal_inst) / (mean_nvR * EV)
    EHe_full = np.mean(U_He_full_inst) / (mean_nvR * EV)
    Eqe_thermo = EHe_full - EHe_ideal
    Eg_exact = np.mean(U_G_inst) / (mean_nvR * EV)

    # 2. DAKEYO+26 TRUNCATED FORMALISM (Eq. 27-37, evaluated on this window)
    V0 = np.mean(V, axis=0)
    B0 = np.mean(B, axis=0)
    rho0 = np.mean(rho)
    b0 = B0 / np.sqrt(MU0 * rho0)
    dV = V - V0
    dB = B - B0
    db = dB / np.sqrt(MU0 * rho0)
    dv_rms = np.sqrt(np.mean(np.sum(dV**2, axis=1)))
    db_rms = np.sqrt(np.mean(np.sum(db**2, axis=1)))

    # Signed and unsigned cross helicity, residual energy, Alfven ratio, compressibility
    dot_dv_db = np.mean(np.sum(dV * db, axis=1))
    pol_sign = np.sign(B0[0]) if B0[0] != 0 else 1.0
    # Outward cross-helicity > 0 when dv . db has opposite sign to B0_R
    sigma_c = (-pol_sign) * 2.0 * dot_dv_db / (dv_rms**2 + db_rms**2 + 1e-30)
    sigma_r = (dv_rms**2 - db_rms**2) / (dv_rms**2 + db_rms**2 + 1e-30)
    rA = (dv_rms**2) / (db_rms**2 + 1e-30)
    cos_vb_abs = abs(dot_dv_db) / (dv_rms * db_rms + 1e-30)
    CB = np.std(Bmag) / (np.sqrt(np.mean(np.sum(dB**2, axis=1))) + 1e-30)
    vA_mean = np.mean(Bmag / np.sqrt(MU0 * rho))
    MA = V0[0] / (vA_mean + 1e-30)
    z_sb = 0.5 * (1.0 - pol_sign * bh[:, 0])

    # Dakeyo+26 terms (eV per proton-electron pair)
    Ek_dak = 0.5 * M_PE * np.dot(V0, V0) / EV
    EHp_dak = 2.5 * np.mean(Tp_use_eV)
    EHe_dak = 2.5 * np.mean(Te_eV)
    Eg_dak = -M_PE * GMSUN / (r_mean * RSUN * EV)
    S0_R = (np.dot(B0, B0) * V0[0] - np.dot(V0, B0) * B0[0]) / MU0
    ES0_dak = S0_R / (mean_n * V0[0] * EV)  # Canonical +S0_R (note Eq. 36 typo had minus sign)
    # Dakeyo Eq. (28): dU2_R = 1/2 rho0 dv^2 v0R + rho0 db^2 v0R + rho0 dv db |cos| |b0R|
    # Note: also compute signed version using actual -rho0 <dv.db> b0R (exact Eq. 22)
    dU2_dak_abs = rho0 * (0.5 * dv_rms**2 * V0[0] + db_rms**2 * V0[0] + dv_rms * db_rms * cos_vb_abs * abs(b0[0]))
    dU2_eq22_signed = rho0 * (0.5 * dv_rms**2 * V0[0] + db_rms**2 * V0[0] - dot_dv_db * b0[0])
    Ew2_dak = dU2_dak_abs / (mean_n * V0[0] * EV)
    Ew2_signed = dU2_eq22_signed / (mean_n * V0[0] * EV)

    # Individual omitted nonlinear terms (constant-rho0 decomposition, in eV):
    K2_rey = rho0 * np.mean(np.sum(V0 * dV, axis=1) * dV[:, 0]) / (mean_nvR * EV)
    K3_skew = 0.5 * rho0 * np.mean(np.sum(dV**2, axis=1) * dV[:, 0]) / (mean_nvR * EV)
    S2_long = np.mean(2.0 * np.sum(B0 * dB, axis=1) * dV[:, 0]
                      - np.sum(V0 * dB, axis=1) * dB[:, 0]
                      - np.sum(dV * B0, axis=1) * dB[:, 0]) / (MU0 * mean_nvR * EV)
    S3_cub = np.mean(np.sum(dB**2, axis=1) * dV[:, 0] - np.sum(dV * dB, axis=1) * dB[:, 0]) / (MU0 * mean_nvR * EV)
    # Compressible density-velocity-kinetic covariance: (Ek_exact - (Ek_dak + K2_dakeyo + K2_rey + K3_skew))
    K_incomp_sum = (0.5 * rho0 * np.dot(V0, V0) * V0[0] + 0.5 * rho0 * dv_rms**2 * V0[0]) / (mean_nvR * EV) + K2_rey + K3_skew
    K_comp_cov = Ek_exact - K_incomp_sum

    # Total energies (eV)
    Etot_dak = Ek_dak + EHp_dak + EHe_dak + Eg_dak + ES0_dak + Ew2_dak
    Etot_exact_no_qe = Ek_exact + EHp_cgl + EHe_ideal + Eg_exact + ES_exact
    Etot_exact_full = Ek_exact + EHp_cgl + EHe_full + Eg_exact + ES_exact

    # Normalized invariants: mass flux n*vR*(r/Rs)^2 (cm^-3 km/s Rs^2 -> or normalized at 1 AU) & magnetic flux B_R*(r/Rs)^2
    Fmass_1au = np.mean(n_cm3 * V_kms[:, 0] * (r_Rs / RS_PER_AU)**2)
    FBR_1au = np.mean(B_nT[:, 0] * (r_Rs / RS_PER_AU)**2)
    FabsBR_1au = np.mean(np.abs(B_nT[:, 0]) * (r_Rs / RS_PER_AU)**2)

    # Wave pressure P_w = <dB^2> / (2 mu0) (nPa) and proton/electron pressures
    Pw_nPa = np.mean(np.sum(dB**2, axis=1)) / (2.0 * MU0) * 1e9
    Pe_nPa = np.mean(n * Te_J) * 1e9
    Pp_nPa = np.mean(n * Tp_J) * 1e9
    beta_p = np.mean(2.0 * MU0 * n * Tp_J / np.maximum(Bmag**2, 1e-24))

    return {
        "n_pts": int(len(n)),
        "r_Rs": float(r_mean),
        "n_cm3": float(np.mean(n_cm3)),
        "vR_kms": float(V0[0] / 1e3),
        "v_mag_kms": float(np.mean(np.sqrt(v_sq)) / 1e3),
        "vA_kms": float(vA_mean / 1e3),
        "MA": float(MA),
        "BR_nT": float(B0[0] * 1e9),
        "Bmag_nT": float(np.mean(Bmag) * 1e9),
        "theta_BR_deg": float(np.rad2deg(np.arccos(np.clip(abs(B0[0]) / (np.linalg.norm(B0) + 1e-30), 0, 1)))),
        "Tp_eV": float(np.mean(Tp_use_eV)),
        "Tpar_eV": float(np.mean(Tpar_eV)),
        "Tperp_eV": float(np.mean(Tperp_eV)),
        "Te_eV": float(np.mean(Te_eV)),
        "dv_kms": float(dv_rms / 1e3),
        "db_kms": float(db_rms / 1e3),
        "sigma_c": float(sigma_c),
        "sigma_r": float(sigma_r),
        "rA": float(rA),
        "CB": float(CB),
        "beta_p": float(beta_p),
        "z_mean": float(np.mean(z_sb)),
        "z_var": float(np.var(z_sb)),
        "Fmass_1au": float(Fmass_1au),
        "FBR_1au": float(FBR_1au),
        "FabsBR_1au": float(FabsBR_1au),
        "Pw_nPa": float(Pw_nPa),
        "Pe_nPa": float(Pe_nPa),
        "Pp_nPa": float(Pp_nPa),
        # Dakeyo truncated energies (eV)
        "Ek_dak": float(Ek_dak),
        "EHp_dak": float(EHp_dak),
        "EHe_dak": float(EHe_dak),
        "Eg_dak": float(Eg_dak),
        "ES0_dak": float(ES0_dak),
        "Ew2_dak": float(Ew2_dak),
        "Ew2_signed": float(Ew2_signed),
        "Etot_dak": float(Etot_dak),
        # Exact point-by-point Favre energies (eV)
        "Ek_exact": float(Ek_exact),
        "ES_exact": float(ES_exact),
        "EHp_cgl": float(EHp_cgl),
        "EHp_iso": float(EHp_iso),
        "EHe_ideal": float(EHe_ideal),
        "EHe_full": float(EHe_full),
        "Eqe_thermo": float(Eqe_thermo),
        "Eg_exact": float(Eg_exact),
        "Etot_exact_no_qe": float(Etot_exact_no_qe),
        "Etot_exact_full": float(Etot_exact_full),
        # Individual omitted nonlinear & anisotropy diagnostics (eV)
        "dE_cgl_aniso": float(EHp_cgl - EHp_iso),
        "K2_reynolds": float(K2_rey),
        "K3_skewness": float(K3_skew),
        "S2_longitudinal": float(S2_long),
        "S3_cubic": float(S3_cub),
        "K_comp_cov": float(K_comp_cov),
        "dE_EMK_exact_minus_dak": float((Ek_exact + ES_exact) - (Ek_dak + ES0_dak + Ew2_dak)),
        "dE_EMK_exact_minus_eq22": float((Ek_exact + ES_exact) - (Ek_dak + ES0_dak + Ew2_signed)),
    }


def compute_multispecies_alpha_budget(
    n_cm3, Vp_kms, B_nT, Tp_eV, Tpar_p_eV, Tperp_p_eV, Te_eV, r_Rs,
    A_He, Va_kms, Ta_eV, Tpar_a_eV=None, Tperp_a_eV=None,
    n_is_electron=False, gamma_e=1.28, Eqe_per_e_eV=None,
):
    """
    Exact multi-species (proton + alpha + electron) total energy budget normalized per unit
    total mass flux (reported in eV per proton mass m_p, which reduces identically to eV per
    proton-electron pair when A_He = 0).

    Parameters
    ----------
    n_cm3 : 1D array
        Reference density (electron density n_e = n_p + 2*n_alpha if n_is_electron=True,
        else proton density n_p).
    A_He : float or 1D array
        Helium-to-proton number ratio n_alpha / n_p.
    Va_kms : (N, 3) array
        Alpha velocity vector in RTN (km/s).
    Ta_eV, Tpar_a_eV, Tperp_a_eV : float or 1D array
        Alpha temperature(s) in eV.
    Eqe_per_e_eV : float or None
        Optional specific electron heat flux q_eR / (n_e v_eR) in eV per electron.
        If None, Eqe_meas is omitted (only no-qe and Q_e^ext=0 thermo closure returned).
    """
    a_he = np.broadcast_to(np.asarray(A_He, dtype=np.float64), len(n_cm3))
    a_he = np.clip(np.where(np.isfinite(a_he), a_he, 0.0), 0.0, 0.25)
    n_ref = np.asarray(n_cm3, dtype=np.float64) * 1e6
    if n_is_electron:
        n_p = n_ref / (1.0 + 2.0 * a_he)
    else:
        n_p = n_ref
    n_a = a_he * n_p
    n_e = n_p + 2.0 * n_a

    Vp = np.asarray(Vp_kms, dtype=np.float64) * 1e3
    Va = np.asarray(Va_kms, dtype=np.float64) * 1e3
    B = np.asarray(B_nT, dtype=np.float64) * 1e-9
    Bmag = np.linalg.norm(B, axis=1)
    bh = B / np.maximum(Bmag[:, None], 1e-30)
    r_m = np.asarray(r_Rs, dtype=np.float64) * RSUN

    vpR = Vp[:, 0]
    vaR = Va[:, 0]
    # Zero-current electron velocity v_e = (n_p v_p + 2 n_a v_a) / n_e
    Ve = (n_p[:, None] * Vp + 2.0 * n_a[:, None] * Va) / np.maximum(n_e[:, None], 1e-30)
    veR = Ve[:, 0]

    # Exact total mass flux (kg m^-2 s^-1), expressed in equivalent proton-mass flux F_mp = F_m / M_PE
    m_a_ratio = M_ALPHA / MP  # 3.9726
    F_mass_si = MP * n_p * vpR + M_ALPHA * n_a * vaR + ME * n_e * veR
    F_mp = F_mass_si / M_PE
    mean_Fmp = float(np.mean(F_mp))

    # 1. Kinetic flux (p + alpha + electron negligible)
    K_p = 0.5 * MP * n_p * np.sum(Vp**2, axis=1) * vpR
    K_a = 0.5 * M_ALPHA * n_a * np.sum(Va**2, axis=1) * vaR
    Ek_p_amu = float(np.mean(K_p) / (mean_Fmp * EV))
    Ek_a_amu = float(np.mean(K_a) / (mean_Fmp * EV))
    Ek_tot_amu = Ek_p_amu + Ek_a_amu

    # 2. Gyrotropic CGL enthalpy flux (protons + alphas)
    vp_dot_bh = np.sum(Vp * bh, axis=1)
    va_dot_bh = np.sum(Va * bh, axis=1)
    Tpar_p_J = np.asarray(Tpar_p_eV, dtype=np.float64) * EV
    Tperp_p_J = np.asarray(Tperp_p_eV, dtype=np.float64) * EV
    Ta_arr = np.broadcast_to(np.asarray(Ta_eV, dtype=np.float64), len(n_cm3))
    Tpar_a_J = np.broadcast_to(np.asarray(Ta_arr if Tpar_a_eV is None else Tpar_a_eV, dtype=np.float64), len(n_cm3)) * EV
    Tperp_a_J = np.broadcast_to(np.asarray(Ta_arr if Tperp_a_eV is None else Tperp_a_eV, dtype=np.float64), len(n_cm3)) * EV

    U_Hp = n_p * ((0.5 * Tpar_p_J + 2.0 * Tperp_p_J) * vpR + (Tpar_p_J - Tperp_p_J) * vp_dot_bh * bh[:, 0])
    U_Ha = n_a * ((0.5 * Tpar_a_J + 2.0 * Tperp_a_J) * vaR + (Tpar_a_J - Tperp_a_J) * va_dot_bh * bh[:, 0])
    EHp_amu = float(np.mean(U_Hp) / (mean_Fmp * EV))
    EHa_amu = float(np.mean(U_Ha) / (mean_Fmp * EV))

    # 3. Electron ideal enthalpy & thermodynamic Q_e^ext=0 closure
    Te_J = np.asarray(Te_eV, dtype=np.float64) * EV
    U_He_ideal = 2.5 * n_e * Te_J * veR
    c_qe = gamma_e / (gamma_e - 1.0) - 2.5
    U_qe_thermo = c_qe * n_e * Te_J * veR
    EHe_ideal_amu = float(np.mean(U_He_ideal) / (mean_Fmp * EV))
    Eqe_thermo_amu = float(np.mean(U_qe_thermo) / (mean_Fmp * EV))

    # 4. Gravitational flux (exact per-amu invariance!)
    U_G = -F_mass_si * (GMSUN / r_m)
    Eg_amu = float(np.mean(U_G) / (mean_Fmp * EV))

    # 5. Electromagnetic Poynting flux using generalized Ohm's law E = -v_e x B
    ve_dot_B = np.sum(Ve * B, axis=1)
    S_R = (Bmag**2 * veR - ve_dot_B * B[:, 0]) / MU0
    ES_amu = float(np.mean(S_R) / (mean_Fmp * EV))

    Etot_no_qe = Ek_tot_amu + EHp_amu + EHa_amu + EHe_ideal_amu + Eg_amu + ES_amu
    Etot_thermo = Etot_no_qe + Eqe_thermo_amu

    out = {
        "A_He_mean": float(np.mean(a_he)),
        "alpha_mass_flux_frac": float(np.mean(m_a_ratio * n_a * vaR) / mean_Fmp),
        "v_alpha_R_kms": float(np.mean(vaR) / 1e3),
        "dv_ap_kms": float(np.mean(vaR - vpR) / 1e3),
        "T_alpha_eV": float(np.mean(Ta_arr)),
        "Ek_p_amu": Ek_p_amu,
        "Ek_a_amu": Ek_a_amu,
        "Ek_tot_amu": Ek_tot_amu,
        "EHp_amu": EHp_amu,
        "EHa_amu": EHa_amu,
        "EHe_ideal_amu": EHe_ideal_amu,
        "Eqe_thermo_amu": Eqe_thermo_amu,
        "Eg_amu": Eg_amu,
        "ES_amu": ES_amu,
        "Etot_alpha_no_qe_amu": Etot_no_qe,
        "Etot_alpha_thermo_amu": Etot_thermo,
    }
    if Eqe_per_e_eV is not None:
        Eqe_meas_amu = float(np.mean(n_e * veR * Eqe_per_e_eV) / mean_Fmp)
        out["Eqe_meas_amu"] = Eqe_meas_amu
        out["Etot_alpha_meas_qe_amu"] = Etot_no_qe + Eqe_meas_amu
    return out


def compute_spe_pad_flux_diag(ymd, t0, t1, v_rel_vec_kms, bhat_rtn, n_cm3_ref, vR_kms_ref, r_Rs_ref, Te_eV_ref):
    """
    Direct diagnostic from live NASA SPDF PSP SPAN-e L3 PAD (spe_sf0_pad) CDF:
    computes proton-frame electron energy flux (W m^-2 scaled to R_sun, and eV/proton)
    for E >= 50 eV (above spacecraft photoelectron contamination) to independently cross-check
    Rivera et al. (2025) and Halekas et al. (2021, 2023) suprathermal heat-flux ordering.
    Note: 1D pitch-angle-averaged PADs include partial heat-shield FOV blockage at low PA,
    so absolute magnitudes are lower-accuracy than 3D SPAN-Ae/Be VDF fits (Halekas+2020/2023).
    """
    f_pad = _find_cdf("psp_spe_pad", ymd)
    if f_pad is None:
        return None
    ce = cdflib.CDF(f_pad)
    te = epoch_to_unix_sec(ce.varget("Epoch"))
    m = (te >= t0) & (te <= t1)
    if m.sum() < 5:
        return None
    eflux = np.asarray(ce.varget("EFLUX_VS_PA_E")[m], dtype=np.float64)
    pa_deg = np.asarray(ce.varget("PITCHANGLE")[m], dtype=np.float64)
    E_vals = np.asarray(ce.varget("ENERGY_VALS")[m], dtype=np.float64)
    J = np.nanmedian(eflux, axis=0)
    pa = np.deg2rad(np.nanmedian(pa_deg, axis=0))
    E0 = np.nanmedian(E_vals, axis=0)
    if not (np.all(np.isfinite(E0)) and len(E0) >= 8):
        return None

    edges = np.zeros(len(E0) + 1)
    edges[1:-1] = np.sqrt(E0[:-1] * E0[1:])
    edges[0] = E0[0]**2 / edges[1]
    edges[-1] = E0[-1]**2 / edges[-2]
    dE = np.abs(edges[:-1] - edges[1:])
    dtheta = np.deg2rad(15.0)

    u_vec = np.asarray(v_rel_vec_kms, dtype=np.float64) * 1e3
    bhat = np.asarray(bhat_rtn, dtype=np.float64)
    bhat = bhat / max(np.linalg.norm(bhat), 1e-12)
    u_par = float(np.dot(u_vec, bhat))
    u_perp2 = max(0.0, float(np.dot(u_vec, u_vec) - u_par**2))

    # Liouville shift with nominal phi_sc = 5 V, E_meas >= 50 eV
    phi_sc = 5.0
    E_tr = E0 - phi_sc
    okE = (E0 >= 50.0) & (E_tr > 5.0)
    v_tr = np.sqrt(2.0 * E_tr[okE] * EV / ME)
    Jm = np.where(np.isfinite(J[:, okE]), J[:, okE], 0.0)
    dn = (2.0 * np.pi * np.sin(pa)[:, None] * dtheta
          * (E_tr[None, okE] / E0[None, okE]**2) * (Jm / v_tr[None, :]) * dE[None, okE] * 1e4)
    v_par_p = v_tr[None, :] * np.cos(pa)[:, None] - u_par
    v2_p = v_par_p**2 + (v_tr[None, :] * np.sin(pa)[:, None])**2 + u_perp2
    E_p_J = 0.5 * ME * v2_p

    F_p = float(np.sum(dn * v_par_p))
    Q_p = float(np.sum(dn * E_p_J * v_par_p))
    q_zc = Q_p - 2.5 * Te_eV_ref * EV * F_p
    W_pframe_Rsun = Q_p * bhat[0] * (r_Rs_ref**2)
    W_zc_Rsun = q_zc * bhat[0] * (r_Rs_ref**2)
    denom = max(n_cm3_ref * 1e6 * vR_kms_ref * 1e3 * EV, 1e-30)
    return {
        "n_spe_samples": int(m.sum()),
        "W_pframe_Ege50_Rsun_Wm2": round(float(W_pframe_Rsun), 3),
        "W_zc_Ege50_Rsun_Wm2": round(float(W_zc_Rsun), 3),
        "Eqe_pframe_Ege50_eV": round(float(Q_p * bhat[0] / denom), 1),
        "Eqe_zc_Ege50_eV": round(float(q_zc * bhat[0] / denom), 1),
    }


def empirical_halekas_qe_eV(Etot_no_qe_eV, Te_eV, vR_kms, theta_BR_deg, beta_e):
    """
    Two transparent empirical benchmarks for measured PSP electron heat flux q_eR / (n_e v_R)
    in eV per electron-proton pair:
      1. Halekas et al. (2023, ApJ 952, 26, Fig. 2) piecewise interpolation of median measured
         PSP SPAN-e q_E/(n v_R) vs total energy per proton (13.3-50 R_sun):
         ~75 eV (E=350), 50 eV (750), 30 eV (1250), 15 eV (1750), 10 eV (2250).
      2. Halekas et al. (2021, A&A 650, A15, Figs. 6 & 9) beta-regulated saturation-heat-flux
         model: |q_e|/Q_0 = min(0.10, 0.08 / max(beta_e, 0.2)^0.7) * cos(theta_BR) * Q_0/(n v_R),
         where Q_0 = (3/2) n k_B T_e v_te.
    """
    e_knots = np.array([350.0, 750.0, 1250.0, 1750.0, 2250.0])
    q_knots = np.array([75.0, 50.0, 30.0, 15.0, 10.0])
    eqe_hal23 = float(np.interp(Etot_no_qe_eV, e_knots, q_knots))

    v_te_kms = np.sqrt(2.0 * max(Te_eV, 0.5) * EV / ME) / 1e3
    Q0_over_nv_eV = 1.5 * max(Te_eV, 0.5) * (v_te_kms / max(vR_kms, 100.0))
    q_norm = min(0.10, 0.08 / (max(beta_e, 0.2) ** 0.7))
    eqe_hal21 = float(q_norm * np.cos(np.deg2rad(theta_BR_deg)) * Q0_over_nv_eV)
    return eqe_hal23, eqe_hal21
