#!/usr/bin/env python3
"""
Supplemental airtight diagnostics for PC-000993:
  1. SolO high-cadence MAG (rtn-normal, 8 Hz) vs 1-min MAG cadence convergence check at 64 & 125-131 R_sun.
  2. Common-slope + PSP/SolO boundary-step regression (ln E = a0 + Delta_SC * I_SolO + p * ln r)
     across all causal stages (no q_e, measured q_e, Q_e^ext=0 closure, alpha-included, Favre).
  3. Clean radial power-law scalings of v_R, n, T_par, T_perp, T_e, F_mass, F_BR across 11-215 R_sun.

Run:
    OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python3 extra_diagnostics.py
"""
import glob
import json
import os
import re
import socket
from datetime import datetime, timezone

_orig = socket.getaddrinfo
socket.getaddrinfo = lambda h, p, f=0, t=0, pr=0, fl=0: _orig(h, p, socket.AF_INET, t, pr, fl)

import numpy as np
import pandas as pd
import requests
from scipy.stats import f as f_dist

from cdf_loader import (
    CDF_ROOT, compute_window_budget, epoch_to_unix_sec,
    load_ephemeris, load_solo_day,
)
import cdflib

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def check_solo_cadence_convergence():
    """Compare SolO MAG rtn-normal (8 Hz) vs 1-min MAG on 3 benchmark conjunction intervals."""
    out_dir = os.path.join(CDF_ROOT, "solo_mag_norm")
    os.makedirs(out_dir, exist_ok=True)
    sess = requests.Session()
    sess.headers.update({"User-Agent": "Mozilla/5.0"})
    eph_so = load_ephemeris("solo")
    Te_fit = json.load(open(os.path.join(SCRIPT_DIR, "conjunction_budget_results.json")))["live_sqtn_Te_fit"]

    cases = [
        ("E11_slow_alfvenic_SO", "20220226", "2022-02-26 09:00", "2022-02-26 12:00", 1.23),
        ("E11_slow_HCS_SO",      "20220228", "2022-02-28 13:30", "2022-02-28 16:00", 1.23),
        ("E19_alfvenic_slow_SO", "20240401", "2024-04-01 10:00", "2024-04-01 20:00", 1.28),
    ]
    results = []
    for label, ymd, s0, s1, ge in cases:
        local_hits = sorted(glob.glob(os.path.join(out_dir, f"*_{ymd}_*.cdf")))
        if local_hits:
            fpath = local_hits[-1]
        else:
            yr = ymd[:4]
            base = f"https://spdf.gsfc.nasa.gov/pub/data/solar-orbiter/mag/science/l2/rtn-normal/{yr}/"
            r = sess.get(base, timeout=15)
            r.raise_for_status()
            hits = sorted([f for f in re.findall(r'href="([^"]+\.cdf)"', r.text) if f"_{ymd}_" in f])
            if not hits:
                continue
            fpath = os.path.join(out_dir, hits[-1])
            rf = sess.get(base + hits[-1], timeout=60)
            rf.raise_for_status()
            open(fpath, "wb").write(rf.content)

        d1 = load_solo_day(ymd, eph=eph_so)
        t0 = datetime.strptime(s0, "%Y-%m-%d %H:%M").replace(tzinfo=timezone.utc).timestamp()
        t1 = datetime.strptime(s1, "%Y-%m-%d %H:%M").replace(tzinfo=timezone.utc).timestamp()
        m = (d1["t"] >= t0) & (d1["t"] <= t1)

        cm = cdflib.CDF(fpath)
        tm = epoch_to_unix_sec(cm.varget("EPOCH"))
        Bm = np.asarray(cm.varget("B_RTN"), dtype=np.float64)
        ok = np.all(np.isfinite(Bm), axis=1) & (np.abs(Bm[:, 0]) < 1e4)
        tm, Bm = tm[ok], Bm[ok]
        B_hi = np.column_stack([np.interp(d1["t"][m], tm, Bm[:, i]) for i in range(3)])

        p = Te_fit["Te_rv_fit"]
        Te_arr = p["A_eV_at_1Rs_300kms"] * (d1["r_Rs"][m]**p["alpha_r"]) * ((d1["V_kms"][m, 0] / 300.0)**p["beta_v"])
        b_1m = compute_window_budget(d1["n_cm3"][m], d1["V_kms"][m], d1["B_nT"][m],
                                     d1["Tp_eV"][m], d1["Tpar_eV"][m], d1["Tperp_eV"][m],
                                     Te_arr, d1["r_Rs"][m], gamma_e=ge)
        b_hi = compute_window_budget(d1["n_cm3"][m], d1["V_kms"][m], B_hi,
                                     d1["Tp_eV"][m], d1["Tpar_eV"][m], d1["Tperp_eV"][m],
                                     Te_arr, d1["r_Rs"][m], gamma_e=ge)
        results.append({
            "id": label, "r_Rs": round(b_1m["r_Rs"], 1),
            "Ew2_1m": round(b_1m["Ew2_dak"], 2), "Ew2_8Hz": round(b_hi["Ew2_dak"], 2),
            "ES_1m": round(b_1m["ES_exact"], 2), "ES_8Hz": round(b_hi["ES_exact"], 2),
            "Etot_noqe_1m": round(b_1m["Etot_exact_no_qe"], 2), "Etot_noqe_8Hz": round(b_hi["Etot_exact_no_qe"], 2),
            "Etot_1m": round(b_1m["Etot_exact_full"], 2), "Etot_8Hz": round(b_hi["Etot_exact_full"], 2),
            "delta_Etot_pct": round((b_hi["Etot_exact_full"] - b_1m["Etot_exact_full"]) / b_1m["Etot_exact_full"] * 100.0, 2),
            "rA_1m": round(b_1m["rA"], 3), "rA_8Hz": round(b_hi["rA"], 3),
            "sig_c_1m": round(b_1m["sigma_c"], 3), "sig_c_8Hz": round(b_hi["sigma_c"], 3),
        })
    return results


def boundary_step_regression():
    """
    Test H0 (continuous power law across PSP+SolO) vs H1 (common radial slope p + single
    PSP->SolO mission-sampling step offset Delta_SC):
        ln E(r) = a0 + p * ln(r) + Delta_SC * I(SolO)
    """
    st = json.load(open(os.path.join(SCRIPT_DIR, "statistical_budget_results.json")))
    bdf = pd.DataFrame(st["radial_bins_table"])
    r = bdf["r_Rs"].values
    is_so = (bdf["sc"].values == "SolO").astype(float)
    lr = np.log(r)

    cols = [
        "E_step0_dak_plug", "E_win_dak_mean", "E_step2_cgl_mean",
        "E_step2a_alpha_noqe_mean", "E_step2a_alpha_meas_r25_mean",
        "E_step3m_meas_qe_flat_mean", "E_step3m_meas_qe_r25_mean",
        "E_step3_qe_mean", "E_step4_favre_noqe", "E_step4_favre_meas_r25", "E_step4_favre_full",
    ]
    out = {}
    for col in cols:
        if col not in bdf.columns:
            continue
        ly = np.log(bdf[col].values)
        X0 = np.column_stack([np.ones_like(lr), lr])
        b0, _, _, _ = np.linalg.lstsq(X0, ly, rcond=None)
        rss0 = float(np.sum((ly - X0 @ b0)**2))

        X1 = np.column_stack([np.ones_like(lr), lr, is_so])
        b1, _, _, _ = np.linalg.lstsq(X1, ly, rcond=None)
        rss1 = float(np.sum((ly - X1 @ b1)**2))

        n = len(ly)
        F_stat = ((rss0 - rss1) / 1.0) / (rss1 / (n - 3))
        F_pval = float(f_dist.sf(F_stat, 1, n - 3))
        s2 = rss1 / (n - 3)
        cov1 = s2 * np.linalg.inv(X1.T @ X1)
        se_p = float(np.sqrt(cov1[1, 1]))
        se_d = float(np.sqrt(cov1[2, 2]))

        m_p = is_so == 0
        m_s = is_so == 1
        Xp = np.column_stack([np.ones(m_p.sum()), lr[m_p]])
        bp, _, _, _ = np.linalg.lstsq(Xp, ly[m_p], rcond=None)
        sp_se = float(np.sqrt((np.sum((ly[m_p] - Xp @ bp)**2) / (m_p.sum() - 2)) * np.linalg.inv(Xp.T @ Xp)[1, 1]))

        Xs = np.column_stack([np.ones(m_s.sum()), lr[m_s]])
        bs, _, _, _ = np.linalg.lstsq(Xs, ly[m_s], rcond=None)
        ss_se = float(np.sqrt((np.sum((ly[m_s] - Xs @ bs)**2) / (m_s.sum() - 2)) * np.linalg.inv(Xs.T @ Xs)[1, 1]))

        out[col] = {
            "single_powerlaw_p": round(float(b0[1]), 4),
            "common_slope_with_step_p": round(float(b1[1]), 4),
            "common_slope_se": round(se_p, 4),
            "common_slope_implied_14_203_pct": round(((203.0 / 14.0)**float(b1[1]) - 1.0) * 100.0, 2),
            "step_jump_Delta_SC_pct": round((np.exp(float(b1[2])) - 1.0) * 100.0, 2),
            "step_jump_se_pct": round(np.exp(float(b1[2])) * se_d * 100.0, 2),
            "F_stat_step": round(float(F_stat), 2),
            "F_pval_step": round(F_pval, 4),
            "psp_only_p": [round(float(bp[1]), 4), round(sp_se, 4)],
            "solo_only_p": [round(float(bs[1]), 4), round(ss_se, 4)],
        }

    prof = {}
    for col in ["vR_kms", "n_cm3", "Tp_eV", "Tpar_eV", "Tperp_eV", "Te_eV", "Fmass_1au", "FabsBR_1au"]:
        ly = np.log(bdf[col].values)
        X = np.column_stack([np.ones_like(lr), lr])
        b, _, _, _ = np.linalg.lstsq(X, ly, rcond=None)
        se = float(np.sqrt((np.sum((ly - X @ b)**2) / (len(ly) - 2)) * np.linalg.inv(X.T @ X)[1, 1]))
        prof[col] = {"slope_r": round(float(b[1]), 4), "se": round(se, 4)}
    return {"step_regression": out, "radial_profile_scalings": prof}


if __name__ == "__main__":
    print("1. Checking SolO MAG 8-Hz (rtn-normal) vs 1-min cadence convergence...")
    so_cad = check_solo_cadence_convergence()
    for r in so_cad:
        print(f"  {r['id']:22s} (r={r['r_Rs']:5.1f} Rs): Ew2={r['Ew2_1m']}->{r['Ew2_8Hz']}, ES={r['ES_1m']}->{r['ES_8Hz']}, "
              f"Etot={r['Etot_1m']}->{r['Etot_8Hz']} ({r['delta_Etot_pct']:+.2f}%), rA={r['rA_1m']}->{r['rA_8Hz']}")

    print("\n2. Common-slope + PSP/SolO boundary-step regression (20 mag4 radial bins)...")
    reg = boundary_step_regression()
    for k, v in reg["step_regression"].items():
        print(f"  {k:28s}: single_p={v['single_powerlaw_p']:+.4f} | with_step_p={v['common_slope_with_step_p']:+.4f}±{v['common_slope_se']:.4f} "
              f"({v['common_slope_implied_14_203_pct']:+5.1f}%), step={v['step_jump_Delta_SC_pct']:+5.1f}±{v['step_jump_se_pct']:4.1f}% (F={v['F_stat_step']:.2f}, p={v['F_pval_step']:.3f}) | "
              f"PSP_p={v['psp_only_p'][0]:+.3f}±{v['psp_only_p'][1]:.3f}, SolO_p={v['solo_only_p'][0]:+.3f}±{v['solo_only_p'][1]:.3f}")
    print("\n3. Radial profile scalings:")
    for k, v in reg["radial_profile_scalings"].items():
        print(f"  {k:12s}: r^{v['slope_r']:+.4f} ± {v['se']:.4f}")

    out = {"solo_cadence_convergence": so_cad, **reg}
    out_path = os.path.join(SCRIPT_DIR, "extra_diagnostics_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")
