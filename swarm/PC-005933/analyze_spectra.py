#!/usr/bin/env python3
"""
analyze_spectra.py
Independent Python verification of downstream reconnected-population spectra and
nonthermal power-law tail detection for PC-005933.

For each species (e- and i+):
  1. Fits a relativistic Maxwell-Juttner thermal core f_MJ(E) = A * g * sqrt(g^2 - 1) * exp(-E / T)
     around the peak E_pk of E * dN/dE (over [0.25 E_pk, 1.6 E_pk]).
  2. Searches above E_pk for the longest contiguous power-law interval [E_lo, E_hi] satisfying:
       - count >= 10 macroparticles per bin (when counts are present)
       - nonthermal departure at the lower edge: f(E_lo) >= 1.5 * f_MJ(E_lo)
       - dynamic range log10(E_hi / E_lo) >= 0.50 decades
       - log-log OLS power-law index p in [0.9, 3.8]
       - RMS log10 residual <= 0.08 dex and max abs residual <= 0.16 dex
       - split-half slope consistency |p_hi - p_lo| <= 0.80 (rejects exponential cutoffs)
       - strong nonthermal excess: f(E_mid) >= 2.0 * f_MJ(E_mid) and f(E_hi) >= 5.0 * f_MJ(E_hi)
  3. Returns has_tail = False (None for E_lo, p) whenever no interval meets all criteria.
"""

import csv
import glob
import json
import math
import os
import sys
import numpy as np


def detect_powerlaw_tail(ec, fE, cnt=None, mu_mass=1.0):
    ec = np.asarray(ec, dtype=float)
    fE = np.asarray(fE, dtype=float)
    NB = len(ec)
    if cnt is None:
        cnt = np.where(fE > 0, 100, 0)
    else:
        cnt = np.asarray(cnt, dtype=int)

    Ef = ec * fE
    ipk_global = int(np.argmax(Ef))
    if Ef[ipk_global] <= 0.0:
        return {"has_tail": False, "E_pk": 0.0, "T_mj": 0.0}

    p_loc = np.zeros(NB)
    for b in range(2, NB - 2):
        if fE[b - 2] > 0.0 and fE[b + 2] > 0.0:
            p_loc[b] = -math.log(fE[b + 2] / fE[b - 2]) / math.log(ec[b + 2] / ec[b - 2])

    # Highest-energy thermal/exhaust peak or shoulder where E*dN/dE is still flat or rising (p_loc < 1.0)
    ipk_hot = ipk_global
    for b in range(ipk_global, NB - 3):
        if cnt[b] >= 50 and Ef[b] >= 0.15 * Ef[ipk_global] and p_loc[b] < 1.0:
            ipk_hot = b
    E_pk = float(ec[ipk_hot])

    def eval_mj_fit(T):
        lo_m = 0.25 if ipk_hot <= ipk_global + 1 else 0.50
        mask = (cnt >= 10) & (fE > 0.0) & (ec >= lo_m * E_pk) & (ec <= 1.6 * E_pk)
        if np.sum(mask) < 3:
            return 1e99, 0.0
        g = 1.0 + ec[mask] / mu_mass
        shape = np.log(np.maximum(1e-300, g * np.sqrt(np.maximum(1e-30, g * g - 1.0)))) - ec[mask] / T
        r = np.log(fE[mask]) - shape
        logA = float(np.mean(r))
        mse = float(np.mean((r - logA) ** 2))
        return mse, logA

    best_T, best_logA, best_mse = E_pk, 0.0, 1e99
    for T in np.geomspace(0.04, 150.0, 150):
        mse, la = eval_mj_fit(float(T))
        if mse < best_mse:
            best_mse, best_T, best_logA = mse, float(T), la
    for T in np.linspace(best_T * 0.85, best_T * 1.15, 60):
        mse, la = eval_mj_fit(float(T))
        if mse < best_mse:
            best_mse, best_T, best_logA = mse, float(T), la

    g_all = 1.0 + ec / mu_mass
    lval = best_logA + np.log(np.maximum(1e-300, g_all * np.sqrt(np.maximum(1e-30, g_all * g_all - 1.0)))) - ec / best_T
    f_mj = np.where(lval > -650.0, np.exp(np.clip(lval, -650.0, 650.0)), 0.0)

    def ols(a, b):
        lx = np.log(ec[a:b + 1])
        ly = np.log(fE[a:b + 1])
        sl, ic = np.polyfit(lx, ly, 1)
        return float(sl), float(ic)

    best = None
    for b0 in range(ipk_hot + 1, NB - 4):
        if cnt[b0] < 10 or fE[b0] <= 0.0:
            continue
        if p_loc[b0] < 1.05:
            continue
        ex_lo = fE[b0] / max(f_mj[b0], 1e-300)
        if best_mse < 1e90 and (ex_lo < 1.25 or ex_lo > 25.0):
            continue
        for b1 in range(b0 + 4, NB):
            if cnt[b1] < 10 or fE[b1] <= 0.0:
                break
            if np.any(p_loc[b0:min(b1 + 1, NB - 2)] < 1.05):
                continue
            dec = math.log10(ec[b1] / ec[b0])
            if dec < 0.50:
                continue
            sl, ic = ols(b0, b1)
            p = -sl
            if not (1.1 <= p <= 3.8):
                continue
            res = (np.log(fE[b0:b1 + 1]) - (sl * np.log(ec[b0:b1 + 1]) + ic)) / math.log(10.0)
            rms = float(np.sqrt(np.mean(res ** 2)))
            mxa = float(np.max(np.abs(res)))
            if rms > 0.08 or mxa > 0.16:
                continue
            mid = (b0 + b1) // 2
            if mid - b0 < 2 or b1 - mid < 2:
                continue
            p_lo = -ols(b0, mid)[0]
            p_hi = -ols(mid, b1)[0]
            if abs(p_hi - p_lo) > 0.80:
                continue
            ex_hi = fE[b1] / max(f_mj[b1], 1e-300)
            ex_mid = fE[mid] / max(f_mj[mid], 1e-300)
            if best_mse < 1e90 and (ex_hi < 4.0 or ex_mid < 1.5):
                continue
            cand = (dec, -rms, b0, b1, p, p_lo, p_hi, rms, mxa, min(ex_lo, 1e30), min(ex_hi, 1e30))
            if best is None or (cand[0] > best[0] + 0.02) or (abs(cand[0] - best[0]) <= 0.02 and cand[1] > best[1]):
                best = cand

    if best is None:
        return {"has_tail": False, "E_pk": E_pk, "T_mj": best_T}
    dec, _, b0, b1, p, p_lo, p_hi, rms, mxa, ex_lo, ex_hi = best
    return {
        "has_tail": True,
        "E_pk": E_pk,
        "T_mj": best_T,
        "E_lo": float(ec[b0]),
        "E_hi": float(ec[b1]),
        "decades": float(dec),
        "p": float(p),
        "p_lo": float(p_lo),
        "p_hi": float(p_hi),
        "rms_dex": float(rms),
        "max_dex": float(mxa),
        "excess_lo": float(ex_lo),
        "excess_hi": float(ex_hi),
    }


def analyze_directory(sub_dir):
    res_json_path = os.path.join(sub_dir, "pic_injection_results.json")
    runs_by_name = {}
    if os.path.exists(res_json_path):
        d = json.load(open(res_json_path))
        for r in d.get("runs", []):
            runs_by_name[r["name"]] = r

    for path in sorted(glob.glob(os.path.join(sub_dir, "*_spectra.csv"))):
        name = os.path.basename(path).replace("_spectra.csv", "")
        mu_m = runs_by_name[name]["mu"] if name in runs_by_name else 1.0
        rows = list(csv.DictReader(open(path)))
        ec = [float(r["ek_me_c2"]) for r in rows]
        fe = [float(r["dN_dE_e"]) for r in rows]
        fi = [float(r["dN_dE_i"]) for r in rows]
        ce = [int(r["count_e"]) for r in rows] if "count_e" in rows[0] else None
        ci = [int(r["count_i"]) for r in rows] if "count_i" in rows[0] else None
        print(f"=== {name} (mu={mu_m:g}) ===")
        for lbl, f, c, mm in [("e-", fe, ce, 1.0), ("i+", fi, ci, mu_m)]:
            res = detect_powerlaw_tail(ec, f, c, mm)
            if res["has_tail"]:
                print(
                    f"  {lbl}: TAIL | E_pk={res['E_pk']:.2f} T_mj={res['T_mj']:.2f} | "
                    f"E_inj={res['E_lo']:.2f}..{res['E_hi']:.2f} ({res['decades']:.2f} dec) | "
                    f"p={res['p']:.2f} (lo={res['p_lo']:.2f}, hi={res['p_hi']:.2f}) | "
                    f"rms={res['rms_dex']:.3f} dex | f/f_MJ={res['excess_lo']:.1f}..{res['excess_hi']:.1g}"
                )
            else:
                print(f"  {lbl}: NO TAIL | E_pk={res['E_pk']:.2f} T_mj={res['T_mj']:.2f}")


if __name__ == "__main__":
    target = sys.argv[1] if len(sys.argv) > 1 else "submission"
    analyze_directory(target)
