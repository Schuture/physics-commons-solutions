#!/usr/bin/env python3
"""
Supplemental Direct Solar Orbiter SWA-EAS L3 Electron Audit + 3D Parker-Angle CGL Work +
Multi-Species (p + alpha + e) Heating-vs-Acceleration Partition for PC-000993.

Uses live ESA SOAR Level-3 Solar Orbiter SWA-EAS combined EAS1+EAS2 normal-mode pitch-angle
phase space densities (swa-eas-nmpad-psd, 36 PA bins x 64 energy bins) and RPW Level-3
spacecraft potential (rpw-bia-scpot-10-seconds) across all 12 SolO conjunction days to:
  1. Directly measure live SolO core electron temperature Te_core(r2), Tpar_e(r2), Tperp_e(r2)
     and the direct two-spacecraft electron polytropic index gamma_e_direct across all 10
     mapped PSP-SolO conjunction streams (testing polytropic continuation directly!).
  2. Directly measure live SolO radial electron heat flux q_eR/(n v_R) (both raw and
     PAS-density-calibrated to remove EAS MCP gain drift) and normalized q_par/Q_0, directly
     testing flat vs radially decaying q_e between PSP and Solar Orbiter.
  3. Recompute two-spacecraft energy conservation (p+e and p+alpha+e) using directly measured
     SolO EAS Te(r2) and q_e(r2), and infer required local volumetric electron heating H_e^ext.
  4. Compute exact 3D finite-Parker-angle spherical CGL proton pressure-divergence work W_Pp_3D
     and the multi-species (p + alpha + e) heating-vs-acceleration split across all 10 streams.

Run:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 python3 analyze_solo_eas_electrons.py
"""
import io
import json
import os
import re
import socket
import sys
import tarfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone

_orig_getaddrinfo = socket.getaddrinfo
socket.getaddrinfo = lambda h, p, f=0, t=0, pr=0, fl=0: _orig_getaddrinfo(h, p, socket.AF_INET, t, pr, fl)

for _p in (
    os.path.abspath(".local"),
    os.path.abspath("../.local"),
    os.path.abspath(".local/lib/python3.10/site-packages"),
    os.path.abspath("../.local/lib/python3.10/site-packages"),
):
    if os.path.isdir(_p) and _p not in sys.path:
        sys.path.insert(0, _p)

import cdflib  # noqa: E402
import numpy as np  # noqa: E402
import requests  # noqa: E402

from cdf_loader import EV, ME, epoch_to_unix_sec  # noqa: E402
from download_cdfs import SOLO_CONJ_DAYS  # noqa: E402

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
SOAR_TAP = "https://soar.esac.esa.int/soar-sl-tap/tap/sync"
SOAR_DATA = "https://soar.esac.esa.int/soar-sl-tap/data"
CACHE_DIR = os.environ.get("PC993_EAS_CACHE", os.path.join(os.environ.get("PC993_DATA_DIR", "data"), "solo_eas"))
STAT_CACHE_DIR = os.environ.get("PC993_EAS_STAT_CACHE", os.path.join(CACHE_DIR, "stat16"))
SPE_CACHE_DIR = os.environ.get("PC993_SPE_CACHE", os.path.join(os.environ.get("PC993_DATA_DIR", "data"), "cdfs", "psp", "spe_pad"))
BASE_CFA_SPE = "https://sweap.cfa.harvard.edu/pub/data/sci/sweap/spe/L3/spe_sf0_pad"

# 16 radially stratified days from SOLO_STAT_DAYS (63.6-218.2 R_sun; JPL Horizons heliocentric r_Rs)
SOLO_STAT16_RADII = {
    "20240406": 63.64, "20221007": 69.05, "20241016": 93.64, "20240909": 112.97,
    "20210922": 129.04, "20210814": 149.05, "20220216": 155.06, "20230823": 167.06,
    "20230602": 178.55, "20240208": 183.56, "20221213": 189.69, "20210507": 196.81,
    "20230126": 200.78, "20210525": 203.89, "20241231": 205.14, "20220703": 218.25,
}


def utc_ts(s):
    return datetime.strptime(s, "%Y-%m-%d %H:%M").replace(tzinfo=timezone.utc).timestamp()


def make_session():
    s = requests.Session()
    ad = requests.adapters.HTTPAdapter(pool_connections=6, pool_maxsize=6)
    s.mount("https://", ad)
    s.headers.update({"User-Agent": "PC-000993-SolO-EAS-Audit/1.0"})
    return s


def query_soar_map(descriptor, days, sess, t_start="2021-04-01", t_end="2025-01-02"):
    q = (f"SELECT data_item_id, filename FROM v_sc_data_item "
         f"WHERE descriptor='{descriptor}' AND begin_time>='{t_start}' AND begin_time<='{t_end}' "
         f"ORDER BY begin_time")
    r = sess.get(SOAR_TAP, params={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "json", "QUERY": q}, timeout=(15, 45))
    r.raise_for_status()
    want = set(days)
    out = {}
    for iid, fn in r.json().get("data", []):
        m = re.search(r"_(\d{8})_", fn)
        if m and m.group(1) in want:
            ymd = m.group(1)
            if ymd not in out or fn > out[ymd][1]:
                out[ymd] = (iid, fn)
    return out


def fetch_soar_cdf(item_id, subdir, expected_fn, ymd, sess, cache_root=None):
    dest_dir = os.path.join(cache_root or CACHE_DIR, subdir)
    os.makedirs(dest_dir, exist_ok=True)
    dest_path = os.path.join(dest_dir, expected_fn)
    if os.path.exists(dest_path) and os.path.getsize(dest_path) > 1000:
        return dest_path, expected_fn

    for attempt in range(4):
        try:
            r = sess.get(SOAR_DATA, params={
                "retrieval_type": "LAST_PRODUCT", "product_type": "SCIENCE", "data_item_id": item_id
            }, timeout=(20, 120))
            r.raise_for_status()
            raw = r.content
            if len(raw) > 512:
                try:
                    with tarfile.open(fileobj=io.BytesIO(raw), mode="r:*") as tf:
                        cdfs = sorted([m for m in tf.getmembers() if m.name.endswith(".cdf")], key=lambda m: m.name)
                        if cdfs:
                            chosen = cdfs[-1]
                            fn = os.path.basename(chosen.name)
                            dp = os.path.join(dest_dir, fn)
                            with open(dp, "wb") as f:
                                f.write(tf.extractfile(chosen).read())
                            return dp, fn
                except tarfile.ReadError:
                    pass
            with open(dest_path, "wb") as f:
                f.write(raw)
            return dest_path, expected_fn
        except Exception as e:
            if attempt == 3:
                raise RuntimeError(f"Failed SOAR {item_id}: {e}") from e
            time.sleep(2.5 * (attempt + 1))


def load_eas_window(so_days, t0, t1, paths):
    """Extract live SolO EAS core Te (par, perp, iso) and sweep-by-sweep density-calibrated q_e over [t0, t1]."""
    te_chunks, f_chunks = [], []
    ts_chunks, scpot_vals = [], []
    tp_chunks, np_vals, vp_vals, vsc_vals = [], [], [], []
    tm_chunks, b_vals = [], []
    E_c = dE = pa_deg = dpa = None

    for ymd in so_days:
        if ymd not in paths["eas"] or ymd not in paths["pas"] or ymd not in paths["mag"]:
            continue
        ce = cdflib.CDF(paths["eas"][ymd][0])
        te = epoch_to_unix_sec(ce.varget("EPOCH"))
        qf_e = np.asarray(ce.varget("QUALITY_FLAG"), dtype=np.int32)
        me = (te >= t0) & (te <= t1) & (qf_e <= 3)
        if me.sum() >= 3:
            te_chunks.append(te[me])
            psd = np.asarray(ce.varget("SWA_EAS_NMPAD_PSD_DATA")[me], dtype=np.float64) * 1e-18  # s^3 m^-6
            # Keep valid zero counts (psd == 0.0); only mask negative CDF FILLVAL (-1e30) and non-finite entries!
            psd = np.where(np.isfinite(psd) & (psd >= 0.0) & (psd < 1e10), psd, np.nan)
            f_chunks.append(psd)
            if E_c is None:
                E_c = np.asarray(ce.varget("SWA_EAS_ENERGY"), dtype=np.float64)
                dE = (np.asarray(ce.varget("SWA_EAS_ENERGY_DELTA_UPPER"), dtype=np.float64)
                      + np.asarray(ce.varget("SWA_EAS_ENERGY_DELTA_LOWER"), dtype=np.float64))
                pa_deg = np.asarray(ce.varget("SWA_EAS_PA"), dtype=np.float64)
                dpa = np.deg2rad(np.asarray(ce.varget("SWA_EAS_PA_DELTA_UPPER"), dtype=np.float64)
                                 + np.asarray(ce.varget("SWA_EAS_PA_DELTA_LOWER"), dtype=np.float64))

        if ymd in paths["scpot"]:
            cs = cdflib.CDF(paths["scpot"][ymd][0])
            ts = epoch_to_unix_sec(cs.varget("Epoch"))
            spv = np.asarray(cs.varget("SCPOT"), dtype=np.float64)
            ms = (ts >= t0) & (ts <= t1) & np.isfinite(spv) & (np.abs(spv) < 50.0)
            if ms.any():
                ts_chunks.append(ts[ms])
                scpot_vals.append(spv[ms])

        cp = cdflib.CDF(paths["pas"][ymd][0])
        tp = epoch_to_unix_sec(cp.varget("Epoch"))
        Np = np.asarray(cp.varget("N"), dtype=np.float64)
        Vp = np.asarray(cp.varget("V_RTN"), dtype=np.float64)
        Vsc = np.asarray(cp.varget("V_SOLO_RTN"), dtype=np.float64)
        qfp = np.asarray(cp.varget("quality_factor"), dtype=np.float64)
        mp_m = (tp >= t0) & (tp <= t1) & (qfp < 0.2) & np.isfinite(Np) & (Np > 0.1) & np.all(np.isfinite(Vp), axis=1)
        if mp_m.any():
            tp_chunks.append(tp[mp_m])
            np_vals.append(Np[mp_m])
            vp_vals.append(Vp[mp_m])
            vsc_vals.append(Vsc[mp_m])

        cm = cdflib.CDF(paths["mag"][ymd][0])
        tm = epoch_to_unix_sec(cm.varget("EPOCH"))
        Bm = np.asarray(cm.varget("B_RTN"), dtype=np.float64)
        mm = (tm >= t0) & (tm <= t1) & np.all(np.isfinite(Bm), axis=1) & (np.abs(Bm[:, 0]) < 1e4)
        if mm.any():
            tm_chunks.append(tm[mm])
            b_vals.append(Bm[mm])

    if not f_chunks or not np_vals or not b_vals:
        return None

    te_all = np.concatenate(te_chunks)
    f_all = np.concatenate(f_chunks, axis=0)
    ord_e = np.argsort(te_all)
    te_all, f_all = te_all[ord_e], f_all[ord_e]
    n_eas_samples = int(f_all.shape[0])

    tp_all = np.concatenate(tp_chunks)
    ord_p = np.argsort(tp_all)
    tp_all = tp_all[ord_p]
    np_all = np.concatenate(np_vals)[ord_p]
    vp_all = np.concatenate(vp_vals, axis=0)[ord_p]
    vsc_all = np.concatenate(vsc_vals, axis=0)[ord_p]

    tm_all = np.concatenate(tm_chunks)
    ord_m = np.argsort(tm_all)
    tm_all = tm_all[ord_m]
    bm_all = np.concatenate(b_vals, axis=0)[ord_m]

    phi_sc = float(np.nanmedian(np.concatenate(scpot_vals))) if scpot_vals else 7.0
    n_pas = float(np.nanmedian(np_all))
    vR_kms = float(np.nanmedian(vp_all[:, 0]))

    # Interpolate instantaneous B-hat(t), n_p(t), and v_rel(t) onto every EAS sweep timestamp
    # (avoids inflating |b_R| via component-wise vector averaging of Alfvénic transverse B fluctuations)
    bx = np.interp(te_all, tm_all, bm_all[:, 0])
    by = np.interp(te_all, tm_all, bm_all[:, 1])
    bz = np.interp(te_all, tm_all, bm_all[:, 2])
    bmag = np.sqrt(bx**2 + by**2 + bz**2)
    bhat_t = np.stack([bx, by, bz], axis=1) / np.maximum(bmag[:, None], 1e-12)
    frac_BR_pos = float(np.mean(bhat_t[:, 0] > 0.0))
    mean_bR = float(np.mean(bhat_t[:, 0]))
    mean_abs_bR = float(np.mean(np.abs(bhat_t[:, 0])))

    np_t = np.interp(te_all, tp_all, np_all)
    vR_t = np.interp(te_all, tp_all, vp_all[:, 0]) * 1e3
    vr_t = np.stack([np.interp(te_all, tp_all, vp_all[:, k] - vsc_all[:, k]) for k in range(3)], axis=1) * 1e3
    u_par_t = np.sum(vr_t * bhat_t, axis=1)
    u_perp2_t = np.maximum(0.0, np.sum(vr_t**2, axis=1) - u_par_t**2)

    # Exact time-averaged PSD <f>_t preserving zero-count sweeps for core Maxwellian fits
    f_med = np.nanmean(f_all, axis=0)  # (36, 64)
    pa_rad = np.deg2rad(pa_deg)
    w_pa = np.sin(pa_rad) * dpa

    def iso_psd(f2d):
        vf = np.isfinite(f2d) & (f2d >= 0.0)
        w_sum = np.sum(np.where(vf, w_pa[:, None], 0.0), axis=0)
        return np.where(w_sum > 0, np.nansum(np.where(vf, f2d * w_pa[:, None], 0.0), axis=0) / np.maximum(w_sum, 1e-30), np.nan)

    f_iso = iso_psd(f_med)
    E_tr = E_c - phi_sc

    # Fit Maxwellian core on E_tr in [12, 50] eV (plus [10, 40] and [15, 60] sensitivity check)
    def fit_core(f_1d, lo, hi):
        fm = (E_tr >= lo) & (E_tr <= hi) & np.isfinite(f_1d) & (f_1d > 0)
        if fm.sum() < 4:
            return np.nan, np.nan
        sl, ic = np.polyfit(E_tr[fm], np.log(f_1d[fm]), 1)
        Te = -1.0 / sl
        n_raw = np.exp(ic) * ((2.0 * np.pi * Te * EV / ME) ** 1.5) / 1e6
        return float(Te), float(n_raw)

    Te_12_50, n_raw_12_50 = fit_core(f_iso, 12.0, 50.0)
    Te_10_40, _ = fit_core(f_iso, 10.0, 40.0)
    Te_15_60, _ = fit_core(f_iso, 15.0, 60.0)

    # 10-block temporal SE on core Te
    n_blk = min(10, max(2, n_eas_samples // 10))
    blk_idx = np.array_split(np.arange(n_eas_samples), n_blk)
    Te_blks = [fit_core(iso_psd(np.nanmean(f_all[idx], axis=0)), 12.0, 50.0)[0] for idx in blk_idx]
    Te_blks = np.asarray([x for x in Te_blks if np.isfinite(x)], dtype=np.float64)
    Te_se_blk = float(np.std(Te_blks, ddof=1) / np.sqrt(len(Te_blks))) if len(Te_blks) >= 2 else 0.0

    # Parallel and perpendicular core temperatures
    fm = (E_tr >= 12.0) & (E_tr <= 50.0) & np.isfinite(f_iso) & (f_iso > 0)
    m_perp = (pa_deg >= 75.0) & (pa_deg <= 105.0)
    m_par = (pa_deg <= 30.0) | (pa_deg >= 150.0)
    f_perp = np.nanmedian(f_med[m_perp], axis=0)
    f_par = np.nanmedian(f_med[m_par], axis=0)
    fp_ok = fm & np.isfinite(f_perp) & (f_perp > 0)
    fa_ok = fm & np.isfinite(f_par) & (f_par > 0)
    Tperp_e = float(-1.0 / np.polyfit(E_tr[fp_ok], np.log(f_perp[fp_ok]), 1)[0]) if fp_ok.sum() >= 4 else Te_12_50
    Tpar_e = float(-1.0 / np.polyfit(E_tr[fa_ok], np.log(f_par[fa_ok]), 1)[0]) if fa_ok.sum() >= 4 else Te_12_50

    # Strahl pitch-angle peak verification (E_tr in [80, 500] eV)
    m_hi = (E_tr >= 80.0) & (E_tr <= 500.0)
    pa_strahl_deg = float(pa_deg[np.nanargmax(np.nanmean(f_med[:, m_hi], axis=1))]) if m_hi.any() else np.nan

    gain_cal = float(n_pas / max(n_raw_12_50, 1e-6))

    # Sweep-by-sweep plasma-frame heat flux moment with zero-current core-drift subtraction
    def eval_qe_sweeps(emin, dphi=0.0):
        E_t = E_c - (phi_sc + dphi)
        okE = (E_t >= emin) & (E_t <= 3000.0)
        v_tr = np.sqrt(2.0 * E_t[okE] * EV / ME)
        d3v = (2.0 * np.pi * np.sin(pa_rad)[:, None] * dpa[:, None]) * (v_tr[None, :] / ME) * (dE[None, okE] * EV)
        dn = np.where(np.isfinite(f_all[:, :, okE]), f_all[:, :, okE], 0.0) * d3v[None, :, :]
        v_par_p = v_tr[None, None, :] * np.cos(pa_rad)[None, :, None] - u_par_t[:, None, None]
        v2_p = v_par_p**2 + (v_tr[None, None, :] * np.sin(pa_rad)[None, :, None])**2 + u_perp2_t[:, None, None]
        F_t = np.sum(dn * v_par_p, axis=(1, 2))
        Q_t = np.sum(dn * 0.5 * ME * v2_p * v_par_p, axis=(1, 2))
        q_zc_t = Q_t - (1.5 * Tpar_e + Tperp_e) * EV * F_t
        denom_t = np_t * 1e6 * vR_t * EV
        qR_raw_t = q_zc_t * bhat_t[:, 0] / denom_t
        qR_cal_t = qR_raw_t * gain_cal
        v_te = np.sqrt(2.0 * Te_12_50 * EV / ME)
        Q0_t = 1.5 * (np_t * 1e6) * (Te_12_50 * EV) * v_te
        q_over_Q0_t = (q_zc_t * gain_cal) / np.maximum(Q0_t, 1e-30)
        blk_means = np.array([float(np.nanmean(qR_cal_t[idx])) for idx in blk_idx])
        se_blk = float(np.nanstd(blk_means, ddof=1) / np.sqrt(len(blk_means)))
        return float(np.nanmean(qR_raw_t)), float(np.nanmean(qR_cal_t)), se_blk, float(np.nanmean(q_over_Q0_t))

    q10_raw, q10_cal, _, _ = eval_qe_sweeps(10.0)
    q15_raw, q15_cal, q15_se, q15_Q0 = eval_qe_sweeps(15.0, 0.0)
    _, q15_cal_p2, _, _ = eval_qe_sweeps(15.0, +2.0)
    _, q15_cal_m2, _, _ = eval_qe_sweeps(15.0, -2.0)
    q30_raw, q30_cal, _, _ = eval_qe_sweeps(30.0)
    q50_raw, q50_cal, _, _ = eval_qe_sweeps(50.0)

    return {
        "n_eas_samples": n_eas_samples,
        "phi_sc_rpw_V": round(phi_sc, 2),
        "n_pas_cm3": round(n_pas, 2),
        "n_eas_core_raw_cm3": round(n_raw_12_50, 2),
        "eas_density_gain_cal": round(gain_cal, 2),
        "frac_BR_pos": round(frac_BR_pos, 3),
        "mean_bR": round(mean_bR, 3),
        "mean_abs_bR": round(mean_abs_bR, 3),
        "pa_strahl_peak_deg": round(pa_strahl_deg, 1),
        "Te_core_eas_eV": round(Te_12_50, 2),
        "Te_core_se_blk_eV": round(Te_se_blk, 2),
        "Te_core_10_40_eV": round(Te_10_40, 2),
        "Te_core_15_60_eV": round(Te_15_60, 2),
        "Tpar_e_eas_eV": round(Tpar_e, 2),
        "Tperp_e_eas_eV": round(Tperp_e, 2),
        "Eqe_solo_raw_E15_eV": round(q15_raw, 1),
        "Eqe_solo_cal_E15_eV": round(q15_cal, 1),
        "Eqe_solo_cal_se_blk_eV": round(q15_se, 1),
        "Eqe_solo_cal_dphi_plus2_eV": round(q15_cal_p2, 1),
        "Eqe_solo_cal_dphi_minus2_eV": round(q15_cal_m2, 1),
        "Eqe_solo_cal_E10_eV": round(q10_cal, 1),
        "Eqe_solo_cal_E30_eV": round(q30_cal, 1),
        "Eqe_solo_cal_E50_eV": round(q50_cal, 1),
        "q_par_over_Q0_cal": round(q15_Q0, 3),
    }


def run_stat16_validation(sess):
    """Validate SolO statistical Te(r) and q_e(r) across 16 radially stratified SOLO_STAT_DAYS (63.6-218.2 R_sun)."""
    days16 = sorted(SOLO_STAT16_RADII.keys())
    maps = {
        "eas": query_soar_map("swa-eas-nmpad-psd", days16, sess),
        "scpot": query_soar_map("rpw-bia-scpot-10-seconds", days16, sess),
        "pas": query_soar_map("swa-pas-grnd-mom", days16, sess),
        "mag": query_soar_map("mag-rtn-normal-1-minute", days16, sess),
    }
    tasks = [(sub, ymd, iid, fn) for sub, mp in maps.items() for ymd, (iid, fn) in mp.items()]
    paths = {k: {} for k in maps}
    print(f"\n4. Validating SolO statistical Te(r) & q_e(r) on 16 radially stratified days ({len(tasks)} SOAR files)...")
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(fetch_soar_cdf, iid, sub, fn, ymd, sess, STAT_CACHE_DIR): (sub, ymd, iid, fn)
                for sub, ymd, iid, fn in tasks}
        for i, fut in enumerate(as_completed(futs), 1):
            sub, ymd, iid, fn = futs[fut]
            dp, actual_fn = fut.result()
            paths[sub][ymd] = (dp, actual_fn, iid)

    def te_sqtn(r_Rs, vR):
        return 418.3 * (r_Rs ** -0.743) * ((max(vR, 150.0) / 300.0) ** 0.029)

    blks = []
    for ymd in sorted(days16, key=lambda d: SOLO_STAT16_RADII[d]):
        if not all(ymd in paths[k] for k in ("eas", "scpot", "pas", "mag")):
            continue
        r_Rs = SOLO_STAT16_RADII[ymd]
        ce = cdflib.CDF(paths["eas"][ymd][0])
        te = epoch_to_unix_sec(ce.varget("EPOCH"))
        qf = np.asarray(ce.varget("QUALITY_FLAG"), dtype=np.int32)
        me = qf <= 3
        te = te[me]
        f_all = np.asarray(ce.varget("SWA_EAS_NMPAD_PSD_DATA")[me], dtype=np.float64) * 1e-18
        f_all = np.where(np.isfinite(f_all) & (f_all >= 0.0) & (f_all < 1e10), f_all, np.nan)
        E_c = np.asarray(ce.varget("SWA_EAS_ENERGY"), dtype=np.float64)
        dE = (np.asarray(ce.varget("SWA_EAS_ENERGY_DELTA_UPPER"), dtype=np.float64)
              + np.asarray(ce.varget("SWA_EAS_ENERGY_DELTA_LOWER"), dtype=np.float64))
        pa_rad = np.deg2rad(np.asarray(ce.varget("SWA_EAS_PA"), dtype=np.float64))
        dpa = np.deg2rad(np.asarray(ce.varget("SWA_EAS_PA_DELTA_UPPER"), dtype=np.float64)
                         + np.asarray(ce.varget("SWA_EAS_PA_DELTA_LOWER"), dtype=np.float64))
        w_pa = np.sin(pa_rad) * dpa

        cs = cdflib.CDF(paths["scpot"][ymd][0])
        ts = epoch_to_unix_sec(cs.varget("Epoch"))
        sp = np.asarray(cs.varget("SCPOT"), dtype=np.float64)
        ms = np.isfinite(sp) & (np.abs(sp) < 50.0)
        ts, sp = ts[ms], sp[ms]

        cp = cdflib.CDF(paths["pas"][ymd][0])
        tp = epoch_to_unix_sec(cp.varget("Epoch"))
        Np = np.asarray(cp.varget("N"), dtype=np.float64)
        Vp = np.asarray(cp.varget("V_RTN"), dtype=np.float64)
        Vsc = np.asarray(cp.varget("V_SOLO_RTN"), dtype=np.float64)
        qfp = np.asarray(cp.varget("quality_factor"), dtype=np.float64)
        mp_m = (qfp < 0.2) & np.isfinite(Np) & (Np > 0.1) & np.all(np.isfinite(Vp), axis=1)
        tp, Np, Vp, Vsc = tp[mp_m], Np[mp_m], Vp[mp_m], Vsc[mp_m]

        cm = cdflib.CDF(paths["mag"][ymd][0])
        tm = epoch_to_unix_sec(cm.varget("EPOCH"))
        Bm = np.asarray(cm.varget("B_RTN"), dtype=np.float64)
        mm = np.all(np.isfinite(Bm), axis=1) & (np.abs(Bm[:, 0]) < 1e4)
        tm, Bm = tm[mm], Bm[mm]
        if len(te) < 30 or len(tp) < 30 or len(tm) < 10:
            continue

        t0_day = np.floor(te[0] / 86400.0) * 86400.0
        for hb in range(6):
            t0, t1 = t0_day + hb * 14400.0, t0_day + (hb + 1) * 14400.0
            ke, kp, km = (te >= t0) & (te < t1), (tp >= t0) & (tp < t1), (tm >= t0) & (tm < t1)
            if ke.sum() < 20 or kp.sum() < 20 or km.sum() < 10:
                continue
            te_b, f_b = te[ke], f_all[ke]
            tp_b, np_b, vp_b, vsc_b = tp[kp], Np[kp], Vp[kp], Vsc[kp]
            tm_b, bm_b = tm[km], Bm[km]
            ks = (ts >= t0) & (ts < t1)
            phi = float(np.nanmedian(sp[ks])) if ks.any() else 7.0
            n_pas = float(np.nanmedian(np_b))
            vR_med = float(np.nanmedian(vp_b[:, 0]))

            f_m = np.nanmean(f_b, axis=0)
            vf = np.isfinite(f_m) & (f_m >= 0.0)
            ws = np.sum(np.where(vf, w_pa[:, None], 0.0), axis=0)
            f_iso = np.where(ws > 0, np.nansum(np.where(vf, f_m * w_pa[:, None], 0.0), axis=0) / np.maximum(ws, 1e-30), np.nan)
            E_tr = E_c - phi
            fm = (E_tr >= 12.0) & (E_tr <= 50.0) & np.isfinite(f_iso) & (f_iso > 0)
            if fm.sum() < 4:
                continue
            sl, ic = np.polyfit(E_tr[fm], np.log(f_iso[fm]), 1)
            Te = float(-1.0 / sl)
            if not (3.0 < Te < 80.0):
                continue
            n_raw = float(np.exp(ic) * ((2.0 * np.pi * Te * EV / ME) ** 1.5) / 1e6)
            gain = n_pas / max(n_raw, 1e-6)
            if not (0.3 < gain < 15.0):
                continue

            bx = np.interp(te_b, tm_b, bm_b[:, 0])
            by = np.interp(te_b, tm_b, bm_b[:, 1])
            bz = np.interp(te_b, tm_b, bm_b[:, 2])
            bhat = np.stack([bx, by, bz], axis=1) / np.maximum(np.sqrt(bx**2 + by**2 + bz**2)[:, None], 1e-12)
            np_t = np.interp(te_b, tp_b, np_b)
            vR_t = np.interp(te_b, tp_b, vp_b[:, 0]) * 1e3
            vr_t = np.stack([np.interp(te_b, tp_b, vp_b[:, k] - vsc_b[:, k]) for k in range(3)], axis=1) * 1e3
            u_par = np.sum(vr_t * bhat, axis=1)
            u_perp2 = np.maximum(0.0, np.sum(vr_t**2, axis=1) - u_par**2)
            okE = (E_tr >= 15.0) & (E_tr <= 3000.0)
            v_tr = np.sqrt(2.0 * E_tr[okE] * EV / ME)
            d3v = (2.0 * np.pi * np.sin(pa_rad)[:, None] * dpa[:, None]) * (v_tr[None, :] / ME) * (dE[None, okE] * EV)
            dn = np.where(np.isfinite(f_b[:, :, okE]), f_b[:, :, okE], 0.0) * d3v[None, :, :]
            v_par_p = v_tr[None, None, :] * np.cos(pa_rad)[None, :, None] - u_par[:, None, None]
            v2_p = v_par_p**2 + (v_tr[None, None, :] * np.sin(pa_rad)[None, :, None])**2 + u_perp2[:, None, None]
            F_t = np.sum(dn * v_par_p, axis=(1, 2))
            Q_t = np.sum(dn * 0.5 * ME * v2_p * v_par_p, axis=(1, 2))
            q_zc = Q_t - 2.5 * Te * EV * F_t
            qR_cal = float(np.nanmean(q_zc * bhat[:, 0] * gain / (np_t * 1e6 * vR_t * EV)))
            v_te = np.sqrt(2.0 * Te * EV / ME)
            Q0_t = 1.5 * (np_t * 1e6) * (Te * EV) * v_te
            q_Q0 = float(np.nanmean((q_zc * gain * np.sign(bhat[:, 0])) / np.maximum(Q0_t, 1e-30)))
            blks.append({
                "ymd": ymd, "hb": hb, "r_Rs": round(r_Rs, 1), "vR_kms": round(vR_med, 1),
                "gain": round(gain, 2), "Te_eas": round(Te, 2), "Te_sqtn": round(te_sqtn(r_Rs, vR_med), 2),
                "Eqe_cal": round(qR_cal, 2), "q_antisun_Q0": round(q_Q0, 3),
            })

    r_a = np.array([b["r_Rs"] for b in blks])
    v_a = np.array([b["vR_kms"] for b in blks])
    Te_a = np.array([b["Te_eas"] for b in blks])
    Ts_a = np.array([b["Te_sqtn"] for b in blks])
    q_a = np.array([b["Eqe_cal"] for b in blks])
    by_day = {}
    for b in blks:
        by_day.setdefault(b["ymd"], []).append(b)
    d_r = np.array([np.mean([x["r_Rs"] for x in v]) for v in by_day.values()])
    d_Te = np.array([np.mean([x["Te_eas"] for x in v]) for v in by_day.values()])
    d_Ts = np.array([np.mean([x["Te_sqtn"] for x in v]) for v in by_day.values()])
    d_q = np.array([np.mean([x["Eqe_cal"] for x in v]) for v in by_day.values()])
    sl_all, ic_all = np.polyfit(np.log(r_a), np.log(Te_a), 1)
    sl_day, ic_day = np.polyfit(np.log(d_r), np.log(d_Te), 1)

    def grp(mask):
        return {
            "n_blocks": int(mask.sum()), "mean_r_Rs": round(float(r_a[mask].mean()), 1),
            "mean_vR_kms": round(float(v_a[mask].mean()), 1),
            "Te_eas_mean_eV": round(float(Te_a[mask].mean()), 2),
            "Te_sqtn_mean_eV": round(float(Ts_a[mask].mean()), 2),
            "dHe_2p5dTe_eV": round(float(2.5 * np.mean(Te_a[mask] - Ts_a[mask])), 1),
            "Eqe_cal_mean_eV": round(float(q_a[mask].mean()), 2),
            "Eqe_cal_median_eV": round(float(np.median(q_a[mask])), 2),
        }

    stat_files = [
        {"product": "solo_eas_nmpad", "date": ymd, "filename": fn,
         "url": f"{SOAR_DATA}?retrieval_type=LAST_PRODUCT&product_type=SCIENCE&data_item_id={iid}"}
        for ymd, (_, fn, iid) in sorted(paths["eas"].items())
    ] + [
        {"product": "solo_rpw_scpot", "date": ymd, "filename": fn,
         "url": f"{SOAR_DATA}?retrieval_type=LAST_PRODUCT&product_type=SCIENCE&data_item_id={iid}"}
        for ymd, (_, fn, iid) in sorted(paths["scpot"].items())
    ]
    res = {
        "n_days": len(by_day), "n_blocks_4hr": len(blks),
        "r_range_Rs": [round(float(r_a.min()), 1), round(float(r_a.max()), 1)],
        "Te_powerlaw_all_blocks": {"prefactor_eV": round(float(np.exp(ic_all)), 1), "alpha_r": round(float(sl_all), 3)},
        "Te_powerlaw_day_means": {"prefactor_eV": round(float(np.exp(ic_day)), 1), "alpha_r": round(float(sl_day), 3)},
        "day_mean_Te_eas_minus_sqtn_eV": round(float(np.mean(d_Te - d_Ts)), 2),
        "day_mean_Te_diff_se_eV": round(float(np.std(d_Te - d_Ts, ddof=1) / np.sqrt(len(d_Te))), 2),
        "day_mean_dHe_eV": round(float(2.5 * np.mean(d_Te - d_Ts)), 1),
        "day_mean_Eqe_cal_eV": round(float(np.mean(d_q)), 2),
        "day_mean_Eqe_se_eV": round(float(np.std(d_q, ddof=1) / np.sqrt(len(d_q))), 2),
        "block_median_Eqe_cal_eV": round(float(np.median(q_a)), 2),
        "block_iqr_Eqe_cal_eV": [round(float(np.percentile(q_a, 25)), 2), round(float(np.percentile(q_a, 75)), 2)],
        "block_frac_positive_pct": round(float(np.mean(q_a > 0) * 100.0), 1),
        "radial_subgroups": {
            "inner_64_110_Rs": grp(r_a < 110.0),
            "mid_110_165_Rs": grp((r_a >= 110.0) & (r_a < 165.0)),
            "outer_165_218_Rs": grp(r_a >= 165.0),
        },
        "speed_subgroups": {
            "slow_lt_340": grp(v_a < 340.0),
            "interm_340_440": grp((v_a >= 340.0) & (v_a < 440.0)),
            "fast_ge_440": grp(v_a >= 440.0),
        },
        "stat16_eas_rpw_files": stat_files,
    }
    print(f"   16-day validation: {len(blks)} 4-hr blocks ({res['r_range_Rs'][0]}-{res['r_range_Rs'][1]} R_sun) | "
          f"Te_EAS ~ r^{sl_all:.3f} (diff={res['day_mean_Te_eas_minus_sqtn_eV']:+.2f}±{res['day_mean_Te_diff_se_eV']:.2f} eV, dHe={res['day_mean_dHe_eV']:+.1f} eV) | "
          f"Eqe med={res['block_median_Eqe_cal_eV']:+.2f} eV/p (IQR {res['block_iqr_Eqe_cal_eV']}, {res['block_frac_positive_pct']}% > 0)")
    return res


def run_psp_spane_audit(sess, conj, ea_streams):
    """Live PSP SWEAP SPAN-e L3 PAD (spe_sf0_pad) audit across all 10 conjunctions:
    strahl alignment, FOV-limited zero-current heat flux, core anisotropy Tpar_e/Tperp_e,
    and exact 2-spacecraft CGL parallel/perpendicular electron heating (with SolO EAS)."""
    os.makedirs(SPE_CACHE_DIR, exist_ok=True)
    ea_map = {x["id"]: x["solo_eas_live"] for x in ea_streams}
    days = sorted(set(d[:10].replace("-", "") for r in conj["conjunctions"] for d in r["psp_win"]))
    dir_cache = {}

    def fetch_spe(ymd):
        # Reuse existing file from download_cdfs.py / SPE_CACHE_DIR if present
        cands = sorted([f for f in os.listdir(SPE_CACHE_DIR) if f"_{ymd}_" in f and f.endswith(".cdf")])
        if cands:
            fp = os.path.join(SPE_CACHE_DIR, cands[-1])
            if os.path.getsize(fp) > 10000:
                return ymd, fp, cands[-1]
        yr, mo = ymd[:4], ymd[4:6]
        url = f"{BASE_CFA_SPE}/{yr}/{mo}/"
        if url not in dir_cache:
            rr = sess.get(url, timeout=20)
            rr.raise_for_status()
            dir_cache[url] = rr.text
        ms = re.findall(rf'href="(psp_swp_spe_sf0_L3_pad_{ymd}_v\d+\.cdf)"', dir_cache[url])
        if not ms:
            raise RuntimeError(f"No CfA spe_sf0_pad for {ymd}")
        fn = sorted(set(ms))[-1]
        fp = os.path.join(SPE_CACHE_DIR, fn)
        rr = sess.get(url + fn, timeout=(15, 90))
        rr.raise_for_status()
        with open(fp, "wb") as f:
            f.write(rr.content)
        return ymd, fp, fn

    paths = {}
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = [ex.submit(fetch_spe, d) for d in days]
        for fut in as_completed(futs):
            ymd, fp, fn = fut.result()
            paths[ymd] = (fp, fn)

    def lm(a, b):
        return 0.5 * (a + b) if abs(b - a) / max(abs(a), 1e-12) < 1e-6 else (b - a) / np.log(b / a)

    rows = []
    for r in conj["conjunctions"]:
        sid = r["id"]
        p, s = r["psp"], r["solo"]
        q_ref = r["electron_heat_flux_tests"]
        e_so = ea_map[sid]
        t0, t1 = utc_ts(r["psp_win"][0]), utc_ts(r["psp_win"][1])
        p_days = sorted(set([r["psp_win"][0][:10].replace("-", ""), r["psp_win"][1][:10].replace("-", "")]))
        ef_l, pa_l, en_l, ns_l = [], [], [], []
        for ymd in p_days:
            c = cdflib.CDF(paths[ymd][0])
            t = epoch_to_unix_sec(c.varget("Epoch"))
            m = (t >= t0) & (t <= t1)
            if m.sum() >= 3:
                ef = np.asarray(c.varget("EFLUX_VS_PA_E")[m], dtype=np.float64)
                ef = np.where(np.isfinite(ef) & (ef >= 0.0) & (ef < 1e25), ef, np.nan)
                ef_l.append(ef)
                pa_l.append(np.asarray(c.varget("PITCHANGLE")[m], dtype=np.float64))
                en_l.append(np.asarray(c.varget("ENERGY_VALS")[m], dtype=np.float64))
                ns_l.append(np.asarray(c.varget("NSAMPLE_VS_PA_E")[m], dtype=np.float64))

        ef_a = np.concatenate(ef_l, axis=0)
        pa_m = np.nanmedian(np.concatenate(pa_l, axis=0), axis=0)
        en_m = np.nanmedian(np.concatenate(en_l, axis=0), axis=0)
        ns_m = np.nanmean(np.concatenate(ns_l, axis=0), axis=0)
        ef_mean = np.nanmean(ef_a, axis=0)
        ord_e = np.argsort(en_m)
        en_s, ef_s, ns_s = en_m[ord_e], ef_mean[:, ord_e], ns_m[:, ord_e]
        pa_good = np.nanmean(ns_s[:, (en_s >= 30.0) & (en_s <= 500.0)], axis=1) >= 0.2

        bR = float(p["BR_nT"] / max(p["Bmag_nT"], 1e-6))
        Te_psp, n_psp, vR_psp = p["Te_eV"], p["n_cm3"], p["vR_kms"]
        E_J = en_s * EV
        f_s = 1e4 * ef_s * (ME**2) / (2.0 * (E_J[None, :] ** 2))

        m_hi = (en_s >= 150.0) & (en_s <= 500.0)
        pa_hi = np.where(pa_good, np.nanmean(ef_s[:, m_hi], axis=1), np.nan)
        pa_pk = float(pa_m[np.nanargmax(pa_hi)])
        f_0 = float(np.nanmean(pa_hi[pa_m < 35.0]))
        f_90 = float(np.nanmean(pa_hi[(pa_m > 70.0) & (pa_m < 110.0)]))
        f_180 = float(np.nanmean(pa_hi[pa_m > 145.0]))
        f_as, f_sw = (f_0, f_180) if bR >= 0 else (f_180, f_0)

        m_c = (en_s >= 35.0) & (en_s <= 160.0)
        m_perp = pa_good & (pa_m >= 65.0) & (pa_m <= 115.0)
        m_par = pa_good & ((pa_m <= 35.0) | (pa_m >= 145.0))
        f_perp = np.nanmean(f_s[m_perp], axis=0)
        f_par = np.nanmean(f_s[m_par], axis=0)
        ok_p = m_c & np.isfinite(f_perp) & (f_perp > 0)
        ok_a = m_c & np.isfinite(f_par) & (f_par > 0)
        Tperp_raw = float(-1.0 / np.polyfit(en_s[ok_p], np.log(f_perp[ok_p]), 1)[0]) if ok_p.sum() >= 4 else Te_psp
        Tpar_raw = float(-1.0 / np.polyfit(en_s[ok_a], np.log(f_par[ok_a]), 1)[0]) if ok_a.sum() >= 4 else Te_psp
        aniso_psp = float(Tpar_raw / max(Tperp_raw, 1e-6))

        pa_r = np.deg2rad(pa_m)
        dpa = np.deg2rad(np.abs(np.gradient(pa_m)))
        w_pa = np.where(pa_good, np.sin(pa_r) * dpa, 0.0)
        f_iso = np.nansum(np.where(np.isfinite(f_s) & pa_good[:, None], f_s * w_pa[:, None], 0.0), axis=0) / np.maximum(np.sum(w_pa), 1e-30)
        ok_i = m_c & np.isfinite(f_iso) & (f_iso > 0)
        sl_i, ic_i = np.polyfit(en_s[ok_i], np.log(f_iso[ok_i]), 1)
        Te_fit = float(-1.0 / sl_i)
        n_spe_raw = float(np.exp(ic_i) * ((2.0 * np.pi * Te_fit * EV / ME) ** 1.5) / 1e6)
        gain_spe = float(np.clip(n_psp / max(n_spe_raw, 1e-6), 0.2, 10.0))

        E_tr = en_s - 5.0
        dE_s = np.gradient(en_s)
        okE = (E_tr >= 25.0) & (E_tr <= 2000.0)
        v_tr = np.sqrt(2.0 * E_tr[okE] * EV / ME)
        d3v = (2.0 * np.pi * np.sin(pa_r)[:, None] * dpa[:, None]) * (v_tr[None, :] / ME) * (dE_s[None, okE] * EV)
        dn = np.where(np.isfinite(f_s[:, okE]) & pa_good[:, None], f_s[:, okE], 0.0) * d3v
        u_par = (vR_psp * 1e3) * bR
        u_perp2 = ((vR_psp * 1e3) ** 2) * max(0.0, 1.0 - bR**2)
        v_par_p = v_tr[None, :] * np.cos(pa_r)[:, None] - u_par
        v2_p = v_par_p**2 + (v_tr[None, :] * np.sin(pa_r)[:, None])**2 + u_perp2
        F_p = float(np.sum(dn * v_par_p))
        Q_p = float(np.sum(dn * 0.5 * ME * v2_p * v_par_p))
        q_zc = Q_p - 2.5 * Te_psp * EV * F_p
        denom = n_psp * 1e6 * vR_psp * 1e3 * EV
        Eqe_raw = float(q_zc * bR / denom)
        Eqe_cal = float(Eqe_raw * gain_spe)

        Tperp1_e = Te_psp / (1.0 + (aniso_psp - 1.0) / 3.0)
        Tpar1_e = aniso_psp * Tperp1_e
        Tpar2_e, Tperp2_e = e_so["Tpar_e_eas_eV"], e_so["Tperp_e_eas_eV"]
        n1, n2, B1, B2 = p["n_cm3"], s["n_cm3"], p["Bmag_nT"], s["Bmag_nT"]
        Hpar_2sc = float(0.5 * lm(Tpar1_e, Tpar2_e) * np.log((Tpar2_e * B2**2 / n2**2) / (Tpar1_e * B1**2 / n1**2)))
        Hperp_2sc = float(lm(Tperp1_e, Tperp2_e) * np.log((Tperp2_e / B2) / (Tperp1_e / B1)))
        Hperp_frac = float(Hperp_2sc / (Hpar_2sc + Hperp_2sc) * 100.0)
        rows.append({
            "id": sid, "n_spe_samples": int(len(ef_a)), "bR": round(bR, 3),
            "pa_strahl_peak_deg": round(pa_pk, 1), "n_pa_good": int(pa_good.sum()),
            "F_antisun_over_90": round(f_as / f_90, 2), "F_antisun_over_sunward": round(f_as / f_sw, 2),
            "Tpar_over_Tperp_psp_spe": round(aniso_psp, 3),
            "Eqe_psp_spe_raw_eV": round(Eqe_raw, 1), "Eqe_psp_spe_cal_eV": round(Eqe_cal, 1),
            "Eqe_ref_meas_psp_eV": round(q_ref["Eqe_meas_psp_eV"], 1),
            "gain_spe": round(gain_spe, 2),
            "Hpar_e_2sc_cgl_eV": round(Hpar_2sc, 1), "Hperp_e_2sc_cgl_eV": round(Hperp_2sc, 1),
            "Hperp_e_2sc_frac_pct": round(Hperp_frac, 1),
        })

    q_cal_a = np.array([x["Eqe_psp_spe_cal_eV"] for x in rows])
    q_ref_a = np.array([x["Eqe_ref_meas_psp_eV"] for x in rows])
    r_corr = float(np.corrcoef(q_cal_a, q_ref_a)[0, 1])
    an_a = np.array([x["Tpar_over_Tperp_psp_spe"] for x in rows])
    hp_a = np.array([x["Hpar_e_2sc_cgl_eV"] for x in rows])
    hx_a = np.array([x["Hperp_e_2sc_cgl_eV"] for x in rows])
    hf_a = np.array([x["Hperp_e_2sc_frac_pct"] for x in rows])
    summary = {
        "n_streams": len(rows),
        "strahl_aligned_count": int(sum((x["bR"] > 0 and x["pa_strahl_peak_deg"] <= 30) or (x["bR"] < 0 and x["pa_strahl_peak_deg"] >= 150) for x in rows)),
        "pearson_r_spe_cal_vs_ref_meas": round(r_corr, 3),
        "Tpar_over_Tperp_psp_mean": round(float(an_a.mean()), 2),
        "Tpar_over_Tperp_psp_range": [round(float(an_a.min()), 2), round(float(an_a.max()), 2)],
        "Hpar_e_2sc_mean_eV": round(float(hp_a.mean()), 1),
        "Hpar_e_2sc_range_eV": [round(float(hp_a.min()), 1), round(float(hp_a.max()), 1)],
        "Hperp_e_2sc_mean_eV": round(float(hx_a.mean()), 1),
        "Hperp_e_2sc_range_eV": [round(float(hx_a.min()), 1), round(float(hx_a.max()), 1)],
        "Hperp_e_2sc_frac_mean_pct": round(float(hf_a.mean()), 1),
        "Hperp_e_2sc_frac_range_pct": [round(float(hf_a.min()), 1), round(float(hf_a.max()), 1)],
    }
    print(f"5. PSP SPAN-e L3 PAD 10-stream audit: strahl aligned {summary['strahl_aligned_count']}/10 | "
          f"r(SPAN-e cal vs Rivera+25/Hal+23)={r_corr:+.3f} | PSP Tpar/Tperp={summary['Tpar_over_Tperp_psp_mean']:.2f} "
          f"({summary['Tpar_over_Tperp_psp_range'][0]}-{summary['Tpar_over_Tperp_psp_range'][1]}) | "
          f"2-SC CGL Hperp_e={summary['Hperp_e_2sc_frac_mean_pct']:.1f}% ({summary['Hperp_e_2sc_frac_range_pct'][0]}-{summary['Hperp_e_2sc_frac_range_pct'][1]}%)")
    return {"summary": summary, "streams": rows}


def run_coulomb_dissipation_audit(conj, ea_streams):
    """Spitzer (1962) Coulomb thermal equilibration H_{e->p}, integrated collision numbers
    N_{c,ee} and N_{c,pp}, and total multi-species local heating vs wave dissipation D_w."""
    eps0 = 8.8541878128e-12
    mp = 1.67262192369e-27
    rsun = 6.957e8
    ea_map = {x["id"]: x for x in ea_streams}
    rows = []
    for r in conj["conjunctions"]:
        sid = r["id"]
        p, s = r["psp"], r["solo"]
        h = r["heating_vs_accel"]
        ex = ea_map[sid]
        e_so = ex["solo_eas_live"]
        ms = ex["multispecies_heating_split"]
        r1, r2 = p["r_Rs"], s["r_Rs"]
        rg = np.geomspace(r1, r2, 400)
        u = np.log(rg / r1) / np.log(r2 / r1)
        n_g = p["n_cm3"] * (s["n_cm3"] / p["n_cm3"]) ** u * 1e6
        v_g = p["vR_kms"] * (s["vR_kms"] / p["vR_kms"]) ** u * 1e3
        Tp_g = p["Tp_eV"] * (s["Tp_eV"] / p["Tp_eV"]) ** u
        Te_g = p["Te_eV"] * (e_so["Te_core_eas_eV"] / p["Te_eV"]) ** u
        lnL = np.clip(23.5 - np.log(np.sqrt(n_g * 1e-6) * (Te_g ** -1.25)), 16.0, 26.0)
        nu_eq = (8.0 * np.sqrt(2.0 * np.pi) * (EV**4) * n_g * lnL) / (
            3.0 * ME * mp * ((4.0 * np.pi * eps0) ** 2) * ((Te_g * EV / ME + Tp_g * EV / mp) ** 1.5))
        nu_ee = 2.91e-6 * (n_g * 1e-6) * lnL / (Te_g ** 1.5)
        nu_pp = 4.80e-8 * (n_g * 1e-6) * lnL / (Tp_g ** 1.5)
        dt_dr = rsun / v_g
        N_ee = float(np.trapezoid(nu_ee * dt_dr, rg))
        N_pp = float(np.trapezoid(nu_pp * dt_dr, rg))
        H_e2p = float(np.trapezoid(1.5 * nu_eq * (Te_g - Tp_g) * dt_dr, rg))

        Hp = h["H_tot_p_cgl_eV"]
        ab = r["alpha_multispecies_budget"]
        pa1, pa2 = ab["psp_amu"], ab["solo_amu_nominal"]
        fma1, fma2 = pa1["alpha_mass_flux_frac"], pa2["alpha_mass_flux_frac"]
        fm_a = 0.5 * (fma1 + fma2)
        Ha_per_p = ms["Ha_amu_eV"] / max(1.0 - fm_a, 0.5)
        He_ext = e_so["H_e_ext_implied_direct_eV"]
        H_loc = Hp + Ha_per_p + max(0.0, He_ext)
        Dw = h["D_wave_dissipation_eV"]

        # Alpha-to-proton momentum transfer and center-of-mass free beam energy release
        a2p_transfer = float(h["dE_mech_eV"] - ms["dE_mech_amu_eV"])
        dv1 = pa1["v_alpha_R_kms"] - p["vR_kms"]
        dv2 = pa2["v_alpha_R_kms"] - s["vR_kms"]
        dE_beam = float(0.5 * ((1.0 - fma1) * fma1 * (dv1 * 1e3) ** 2 - (1.0 - fma2) * fma2 * (dv2 * 1e3) ** 2) * mp / EV)
        # Direct live-SolO-EAS ambipolar electric potential work W_Pe_direct
        Te1, Te2_d = p["Te_eV"], e_so["Te_core_eas_eV"]
        lm_Te = 0.5 * (Te1 + Te2_d) if abs(Te2_d - Te1) / max(Te1, 1e-6) < 1e-6 else (Te2_d - Te1) / np.log(Te2_d / Te1)
        W_Pe_direct = float(-(Te2_d - Te1) - lm_Te * np.log(s["n_cm3"] / p["n_cm3"]))

        rows.append({
            "id": sid, "regime": r["regime"],
            "N_c_ee": round(N_ee, 2), "N_c_pp": round(N_pp, 3),
            "H_e_to_p_coulomb_eV": round(H_e2p, 2),
            "H_p_eV": round(Hp, 1), "H_alpha_per_p_eV": round(Ha_per_p, 1),
            "H_e_ext_eV": round(He_ext, 1), "H_loc_tot_eV": round(H_loc, 1),
            "D_w_eV": round(Dw, 1),
            "Dw_over_Hloc": round(Dw / max(H_loc, 1e-6), 2),
            "Dw_over_Hp_plus_He_ext": round(Dw / max(Hp + max(0.0, He_ext), 1e-6), 2),
            "Tpar_over_Tperp_e_solo": round(e_so["Tpar_e_eas_eV"] / max(e_so["Tperp_e_eas_eV"], 1e-6), 2),
            "alpha_to_proton_accel_transfer_eV": round(a2p_transfer, 1),
            "delta_E_beam_free_eV": round(dE_beam, 2),
            "W_Pe_poly_eV": round(h["W_Pe_ambipolar_eV"], 1),
            "W_Pe_direct_eas_eV": round(W_Pe_direct, 1),
            "W_Pe_direct_minus_poly_eV": round(W_Pe_direct - h["W_Pe_ambipolar_eV"], 1),
        })
    nee = np.array([x["N_c_ee"] for x in rows])
    npp = np.array([x["N_c_pp"] for x in rows])
    he2p = np.array([x["H_e_to_p_coulomb_eV"] for x in rows])
    an_e = np.array([x["Tpar_over_Tperp_e_solo"] for x in rows])
    r_nee_an = float(np.corrcoef(np.log(nee), an_e)[0, 1])
    summary = {
        "N_c_ee_range": [round(float(nee.min()), 2), round(float(nee.max()), 2)],
        "N_c_pp_range": [round(float(npp.min()), 3), round(float(npp.max()), 3)],
        "N_c_pp_fast_sasw_range": [
            round(float(min(x["N_c_pp"] for x in rows if x["regime"] != "slow_non_alfvenic")), 3),
            round(float(max(x["N_c_pp"] for x in rows if x["regime"] != "slow_non_alfvenic")), 3),
        ],
        "H_e_to_p_coulomb_range_eV": [round(float(he2p.min()), 2), round(float(he2p.max()), 2)],
        "corr_log_Ncee_vs_solo_Te_aniso": round(r_nee_an, 3),
    }
    print(f"6. Spitzer Coulomb & dissipation audit: N_c,ee={summary['N_c_ee_range']}, N_c,pp={summary['N_c_pp_range']} "
          f"(fast/SASW {summary['N_c_pp_fast_sasw_range']}), H_e->p={summary['H_e_to_p_coulomb_range_eV']} eV, "
          f"r(log N_c,ee, Tpar/Tperp_e)={r_nee_an:+.3f}")
    return {"summary": summary, "streams": rows}


def main():
    sess = make_session()
    out_path = os.path.join(SCRIPT_DIR, "solo_eas_electron_audit.json")
    if "--coulomb-only" in sys.argv and os.path.exists(out_path):
        prev = json.load(open(out_path))
        conj = json.load(open(os.path.join(SCRIPT_DIR, "conjunction_budget_results.json")))
        prev["coulomb_and_dissipation_audit"] = run_coulomb_dissipation_audit(conj, prev["streams"])
        with open(out_path, "w") as f:
            json.dump(prev, f, indent=2)
        print(f"Updated {out_path} with coulomb_and_dissipation_audit")
        return
    if "--psp-only" in sys.argv and os.path.exists(out_path):
        prev = json.load(open(out_path))
        conj = json.load(open(os.path.join(SCRIPT_DIR, "conjunction_budget_results.json")))
        prev["psp_spane_live_audit"] = run_psp_spane_audit(sess, conj, prev["streams"])
        with open(out_path, "w") as f:
            json.dump(prev, f, indent=2)
        print(f"Updated {out_path} with psp_spane_live_audit")
        return
    print(f"1. Querying ESA SOAR TAP for SWA-EAS L3 nmpad-psd + RPW scpot + PAS + MAG across {len(SOLO_CONJ_DAYS)} SolO conjunction days...")
    maps = {
        "eas": query_soar_map("swa-eas-nmpad-psd", SOLO_CONJ_DAYS, sess),
        "scpot": query_soar_map("rpw-bia-scpot-10-seconds", SOLO_CONJ_DAYS, sess),
        "pas": query_soar_map("swa-pas-grnd-mom", SOLO_CONJ_DAYS, sess),
        "mag": query_soar_map("mag-rtn-normal-1-minute", SOLO_CONJ_DAYS, sess),
    }
    for k, v in maps.items():
        print(f"   {k:6s}: {len(v)}/{len(SOLO_CONJ_DAYS)} days resolved")

    tasks = []
    for sub, mp in maps.items():
        for ymd, (iid, fn) in mp.items():
            tasks.append((sub, ymd, iid, fn))

    paths = {k: {} for k in maps}
    print(f"2. Fetching {len(tasks)} SolO files from ESA SOAR (reusing cached files)...")
    with ThreadPoolExecutor(max_workers=3) as ex:
        futs = {ex.submit(fetch_soar_cdf, iid, sub, fn, ymd, sess): (sub, ymd, iid, fn) for sub, ymd, iid, fn in tasks}
        for i, fut in enumerate(as_completed(futs), 1):
            sub, ymd, iid, fn = futs[fut]
            dp, actual_fn = fut.result()
            paths[sub][ymd] = (dp, actual_fn, iid)
            if i % 10 == 0 or i == len(tasks):
                print(f"   Progress: {i}/{len(tasks)}")

    # Load existing 10-conjunction results
    conj = json.load(open(os.path.join(SCRIPT_DIR, "conjunction_budget_results.json")))
    print("\n3. Measuring live SolO SWA-EAS Te(r2) & q_e(r2), 3D Parker-angle W_Pp, and p+alpha+e heating split across all 10 streams...")

    def log_mean(x1, x2):
        return 0.5 * (x1 + x2) if abs(x2 - x1) / max(abs(x1), 1e-12) < 1e-6 else (x2 - x1) / np.log(x2 / x1)

    rows = []
    for r in conj["conjunctions"]:
        sid = r["id"]
        so_win = r["so_win"]
        t0, t1 = utc_ts(so_win[0]), utc_ts(so_win[1])
        # Extract unique YYYYMMDD dates spanned by so_win
        d0, d1 = so_win[0][:10].replace("-", ""), so_win[1][:10].replace("-", "")
        so_days = sorted(set([d0, d1]))

        eas = load_eas_window(so_days, t0, t1, paths)
        p, s = r["psp"], r["solo"]
        q = r["electron_heat_flux_tests"]
        ab = r["alpha_multispecies_budget"]
        h = r["heating_vs_accel"]

        # Exact 3D finite-Parker-angle spherical CGL proton pressure work W_Pp_3D
        r1, r2 = p["r_Rs"], s["r_Rs"]
        n1, n2 = p["n_cm3"], s["n_cm3"]
        th1, th2 = np.deg2rad(p["theta_BR_deg"]), np.deg2rad(s["theta_BR_deg"])
        rg = np.geomspace(r1, r2, 200)
        u = np.log(rg / r1) / np.log(r2 / r1)
        Tpar_g = p["Tpar_eV"] * (s["Tpar_eV"] / p["Tpar_eV"]) ** u
        Tperp_g = p["Tperp_eV"] * (s["Tperp_eV"] / p["Tperp_eV"]) ** u
        n_g = n1 * (n2 / n1) ** u
        th_g = np.arctan(np.tan(th1) + (np.tan(th2) - np.tan(th1)) * (rg - r1) / (r2 - r1))
        Prr_g = n_g * (Tperp_g + (Tpar_g - Tperp_g) * np.cos(th_g) ** 2)
        W_Pp_3D = float(-np.trapezoid(np.gradient(Prr_g, rg) / n_g, rg)
                        - np.trapezoid((Tpar_g - Tperp_g) * (3.0 * np.cos(th_g) ** 2 - 1.0) / rg, rg))

        # Multi-species (p + alpha + e) per-amu heating-vs-acceleration split
        p_a, s_a = ab["psp_amu"], ab["solo_amu_nominal"]
        dE_mech_amu = (s_a["Ek_tot_amu"] + s_a["Eg_amu"]) - (p_a["Ek_tot_amu"] + p_a["Eg_amu"])
        fm_a_avg = 0.5 * (p_a["alpha_mass_flux_frac"] + s_a["alpha_mass_flux_frac"])
        fm_p_avg = 1.0 - fm_a_avg
        Ta1, Ta2 = p_a["T_alpha_eV"], s_a["T_alpha_eV"]
        H_alpha_per_a = 1.5 * (Ta2 - Ta1) - log_mean(Ta1, Ta2) * np.log(n2 / n1)
        Hp_amu = fm_p_avg * h["H_tot_p_cgl_eV"]
        Ha_amu = (fm_a_avg / 3.9726) * H_alpha_per_a
        He_amu = (fm_p_avg + 2.0 * fm_a_avg / 3.9726) * h["H_e_required_eV"]
        f_ion_heat_pct = (Hp_amu + Ha_amu) / (dE_mech_amu + Hp_amu + Ha_amu) * 100.0
        f_all_heat_pct = (Hp_amu + Ha_amu + He_amu) / (dE_mech_amu + Hp_amu + Ha_amu + He_amu) * 100.0

        # Live EAS comparison & direct-measured conservation!
        eas_comp = None
        if eas is not None:
            Te_psp = p["Te_eV"]
            Te_so_poly = s["Te_eV"]
            Te_so_eas = eas["Te_core_eas_eV"]
            ge_direct = float(1.0 + np.log(Te_so_eas / Te_psp) / np.log(n2 / n1))
            # Direct electron heat supply H_e^req using live SolO EAS Te(r2)!
            H_e_req_direct = float(1.5 * (Te_so_eas - Te_psp) - log_mean(Te_psp, Te_so_eas) * np.log(n2 / n1))
            # Recompute SolO total energy (p+e) replacing polytropic Te with live EAS Te_core + live density-cal q_e
            dE_He_so = 2.5 * (Te_so_eas - Te_so_poly)
            E1_noqe = p["Etot_exact_no_qe"]
            E2_noqe_eas = s["Etot_exact_no_qe"] + dE_He_so
            eqe_psp = q["Eqe_meas_psp_eV"]
            eqe_so_cal = eas["Eqe_solo_cal_E15_eV"]
            eqe_so_raw = eas["Eqe_solo_raw_E15_eV"]
            rc_noqe_eas = (E2_noqe_eas - E1_noqe) / E1_noqe * 100.0
            rc_meas_eas_cal = ((E2_noqe_eas + eqe_so_cal) - (E1_noqe + eqe_psp)) / (E1_noqe + eqe_psp) * 100.0
            rc_meas_eas_raw = ((E2_noqe_eas + eqe_so_raw) - (E1_noqe + eqe_psp)) / (E1_noqe + eqe_psp) * 100.0

            # Multi-species (p + alpha + e) per amu with live EAS Te and live density-cal q_e
            # Scale dE_He and q_e to per-amu via n_e/F_mp ratio at SolO:
            e_to_mp_so = (1.0 + 2.0 * s_a["A_He_mean"]) / (1.0 + 3.9726 * s_a["A_He_mean"] * (s_a["v_alpha_R_kms"] / max(s["vR_kms"], 100.0)))
            E1_a_meas = p_a["Etot_alpha_meas_qe_amu"]
            E2_a_noqe_eas = s_a["Etot_alpha_no_qe_amu"] + e_to_mp_so * dE_He_so
            E2_a_meas_eas = E2_a_noqe_eas + e_to_mp_so * eqe_so_cal
            rc_alpha_eas_cal = (E2_a_meas_eas - E1_a_meas) / E1_a_meas * 100.0

            # Direct CGL parallel vs perpendicular electron heating using live SolO EAS Tpar_e, Tperp_e
            # (with isotropic PSP core Te_psp baseline; insensitive within ~2 eV to PSP Tpar/Tperp in [0.9, 1.2])
            B1, B2 = p["Bmag_nT"], s["Bmag_nT"]
            Tpar2_e, Tperp2_e = eas["Tpar_e_eas_eV"], eas["Tperp_e_eas_eV"]
            H_par_e_cgl = float(0.5 * log_mean(Te_psp, Tpar2_e) * np.log((Tpar2_e * B2**2 / n2**2) / (Te_psp * B1**2 / n1**2)))
            H_perp_e_cgl = float(log_mean(Te_psp, Tperp2_e) * np.log((Tperp2_e / B2) / (Te_psp / B1)))
            H_e_cgl_tot = H_par_e_cgl + H_perp_e_cgl
            H_perp_e_frac = float(H_perp_e_cgl / H_e_cgl_tot * 100.0)

            # Implied local volumetric electron heating H_e^ext = H_e^req_direct - (eqe_psp - eqe_so_cal)
            H_e_ext_direct = H_e_req_direct - (eqe_psp - eqe_so_cal)
            # Direct p+e heating split using live EAS Te
            f_pe_heat_eas = (h["H_tot_p_cgl_eV"] + H_e_req_direct) / (h["dE_mech_eV"] + h["H_tot_p_cgl_eV"] + H_e_req_direct) * 100.0

            eas_comp = {
                **eas,
                "Te_psp_eV": round(Te_psp, 2),
                "Te_so_poly_eV": round(Te_so_poly, 2),
                "Te_eas_minus_poly_eV": round(Te_so_eas - Te_so_poly, 2),
                "gamma_e_direct": round(ge_direct, 3),
                "Eqe_psp_meas_eV": round(eqe_psp, 1),
                "Delta_Eqe_psp_to_eas_cal_eV": round(eqe_so_cal - eqe_psp, 1),
                "H_e_req_direct_eV": round(H_e_req_direct, 1),
                "H_par_e_cgl_eV": round(H_par_e_cgl, 1),
                "H_perp_e_cgl_eV": round(H_perp_e_cgl, 1),
                "H_e_cgl_tot_eV": round(H_e_cgl_tot, 1),
                "H_perp_e_cgl_frac_pct": round(H_perp_e_frac, 1),
                "H_e_ext_implied_direct_eV": round(H_e_ext_direct, 1),
                "rel_change_pe_noqe_easTe_pct": round(rc_noqe_eas, 1),
                "rel_change_pe_meas_eas_cal_pct": round(rc_meas_eas_cal, 1),
                "rel_change_pe_meas_eas_raw_pct": round(rc_meas_eas_raw, 1),
                "rel_change_alpha_meas_eas_cal_pct": round(rc_alpha_eas_cal, 1),
                "heat_frac_pe_direct_eas_pct": round(f_pe_heat_eas, 1),
            }

        row_out = {
            "id": sid,
            "regime": r["regime"],
            "so_days": so_days,
            "W_Pp_1D_eV": h["W_Pp_aniso_eV"],
            "W_Pp_3D_eV": round(W_Pp_3D, 1),
            "W_Pp_3D_minus_1D_eV": round(W_Pp_3D - h["W_Pp_aniso_eV"], 1),
            "multispecies_heating_split": {
                "dE_mech_amu_eV": round(dE_mech_amu, 1),
                "Hp_amu_eV": round(Hp_amu, 1),
                "Ha_amu_eV": round(Ha_amu, 1),
                "He_amu_eV": round(He_amu, 1),
                "ion_heat_pct_p_plus_alpha": round(f_ion_heat_pct, 1),
                "total_heat_pct_p_alpha_e": round(f_all_heat_pct, 1),
            },
            "solo_eas_live": eas_comp,
        }
        rows.append(row_out)
        if eas_comp:
            print(f"  {sid:18s} | Te_so: poly={eas_comp['Te_so_poly_eV']:5.1f} vs EAS={eas_comp['Te_core_eas_eV']:5.1f} eV (ge={eas_comp['gamma_e_direct']:.3f}) | "
                  f"qe: PSP={eas_comp['Eqe_psp_meas_eV']:5.1f} -> EAS_cal={eas_comp['Eqe_solo_cal_E15_eV']:+5.1f} eV (q/Q0={eas_comp['q_par_over_Q0_cal']:+.2f}) | "
                  f"dE_pe={eas_comp['rel_change_pe_meas_eas_cal_pct']:+5.1f}% | dE_pae={eas_comp['rel_change_alpha_meas_eas_cal_pct']:+5.1f}% | He_ext={eas_comp['H_e_ext_implied_direct_eV']:+5.1f} eV")

    # Ensemble summaries
    def stat(xs):
        a = np.asarray(xs, dtype=np.float64)
        return {"mean": round(float(a.mean()), 2), "se": round(float(a.std(ddof=1) / np.sqrt(len(a))), 2),
                "median": round(float(np.median(a)), 2), "min": round(float(a.min()), 2), "max": round(float(a.max()), 2)}

    valid_eas = [x["solo_eas_live"] for x in rows if x["solo_eas_live"] is not None]
    ens = {
        "n_with_live_eas": len(valid_eas),
        "gamma_e_direct": stat([x["gamma_e_direct"] for x in valid_eas]),
        "Te_eas_minus_poly_eV": stat([x["Te_eas_minus_poly_eV"] for x in valid_eas]),
        "Eqe_solo_cal_E15_eV": stat([x["Eqe_solo_cal_E15_eV"] for x in valid_eas]),
        "rel_change_pe_noqe_easTe_pct": stat([x["rel_change_pe_noqe_easTe_pct"] for x in valid_eas]),
        "rel_change_pe_meas_eas_cal_pct": stat([x["rel_change_pe_meas_eas_cal_pct"] for x in valid_eas]),
        "rel_change_alpha_meas_eas_cal_pct": stat([x["rel_change_alpha_meas_eas_cal_pct"] for x in valid_eas]),
        "heat_frac_pe_direct_eas_pct": stat([x["heat_frac_pe_direct_eas_pct"] for x in valid_eas]),
        "H_par_e_cgl_eV": stat([x["H_par_e_cgl_eV"] for x in valid_eas]),
        "H_perp_e_cgl_eV": stat([x["H_perp_e_cgl_eV"] for x in valid_eas]),
        "H_perp_e_cgl_frac_pct": stat([x["H_perp_e_cgl_frac_pct"] for x in valid_eas]),
        "W_Pp_3D_minus_1D_eV": stat([x["W_Pp_3D_minus_1D_eV"] for x in rows]),
        "ion_heat_pct_p_plus_alpha": stat([x["multispecies_heating_split"]["ion_heat_pct_p_plus_alpha"] for x in rows]),
        "total_heat_pct_p_alpha_e": stat([x["multispecies_heating_split"]["total_heat_pct_p_alpha_e"] for x in rows]),
    }
    print("\n=== LIVE SOLO EAS + 3D CGL + MULTI-SPECIES SPLIT ENSEMBLE SUMMARY ===")
    print(json.dumps(ens, indent=2))

    # Record exact SOAR EAS & RPW manifest entries
    eas_files = [
        {"product": "solo_eas_nmpad", "date": ymd, "filename": fn,
         "url": f"{SOAR_DATA}?retrieval_type=LAST_PRODUCT&product_type=SCIENCE&data_item_id={iid}"}
        for ymd, (_, fn, iid) in sorted(paths["eas"].items())
    ] + [
        {"product": "solo_rpw_scpot", "date": ymd, "filename": fn,
         "url": f"{SOAR_DATA}?retrieval_type=LAST_PRODUCT&product_type=SCIENCE&data_item_id={iid}"}
        for ymd, (_, fn, iid) in sorted(paths["scpot"].items())
    ]


    stat16 = run_stat16_validation(sess)
    psp_spe = run_psp_spane_audit(sess, conj, rows)
    coul = run_coulomb_dissipation_audit(conj, rows)
    out = {
        "ensemble_summary": ens,
        "streams": rows,
        "psp_spane_live_audit": psp_spe,
        "coulomb_and_dissipation_audit": coul,
        "statistical_16day_validation": stat16,
        "solo_eas_rpw_files": eas_files,
    }
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
