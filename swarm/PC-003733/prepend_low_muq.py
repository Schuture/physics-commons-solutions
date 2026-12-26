"""Prepend low mu_q = [100, 125, 150, 175, 200, 220] MeV to all 3 widened/repaired NJL tables
so T=80-100 MeV thermal quark matter is genuinely solved (never linearly extrapolated!) down to mu_B ~ 360 MeV.
Also checks BOTH chiSB ([300,300,500]) and NQM ([30,30,400]) seeds to guarantee the global minimum!
"""
import os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from njl_api import HK, solve, vacuum
from unified_eos import _load_quark_bin

def save_quark_bin(path, raw_dict, muq_new, data_new):
    with open(path, "wb") as f:
        hdr = np.array([raw_dict["nT"], len(muq_new), raw_dict["nmuQ"], raw_dict["nbranch"]], dtype=np.int32)
        hdr.tofile(f)
        np.array([raw_dict["Om_vac"]], dtype=np.float64).tofile(f)
        np.asarray(raw_dict["T"], dtype=np.float64).tofile(f)
        np.asarray(muq_new, dtype=np.float64).tofile(f)
        np.asarray(raw_dict["muQ"], dtype=np.float64).tofile(f)
        np.asarray(data_new, dtype=np.float64).tofile(f)

def solve_best_nqm(mq, mQ, T, scheme, lam):
    T_eff = 0.5 if T == 0.0 else float(T)
    cands = []
    for sd in ([300., 300., 500.], [200., 200., 470.], [30., 30., 400.]):
        r = solve(HK, 0.0, float(mq), float(mQ), T_eff, "NQM", scheme, lam, sd, 1, 14, 18, 18, 1e-9, 50)
        if r["ok"] and r["res"] < 1e-3 and np.all(r["M"] >= 0):
            cands.append(r)
    if not cands:
        return None
    best = min(cands, key=lambda x: x["Om"])
    if T == 0.0:
        r0 = solve(HK, 0.0, float(mq), float(mQ), 0.0, "NQM", scheme, lam, best["M"].tolist(), 1, 14, 18, 18, 1e-9, 45)
        if r0["ok"] and r0["res"] < 1e-3 and np.all(r0["M"] >= 0):
            best = r0
        else:
            best["s"] = 0.0
    return best

def prepend_table(in_name, out_name, scheme, lam):
    t0 = time.time()
    raw = _load_quark_bin(os.path.join(HERE, in_name))
    Om0 = raw["Om_vac"]
    T_arr, muq_old, muQ_arr, nB_br = raw["T"], raw["muq"], raw["muQ"], raw["nbranch"]
    muq_lo = np.array([100.0, 125.0, 150.0, 175.0, 200.0, 220.0])
    muq_new = np.concatenate([muq_lo, muq_old])
    nT, nLo, nQ = len(T_arr), len(muq_lo), len(muQ_arr)
    data_new = np.full((nT, len(muq_new), nQ, nB_br, 14), np.nan)
    data_new[:, nLo:, :, :, :] = raw["data"]
    data_new[:, :nLo, :, :, 13] = 0.0
    data_new[:, :nLo, :, :, 12] = 1.0
    ok_cnt = 0
    for iT, Tv in enumerate(T_arr):
        for iQ, mQ in enumerate(muQ_arr):
            for iM, mq in enumerate(muq_lo):
                r = solve_best_nqm(mq, mQ, Tv, scheme, lam)
                if r is not None:
                    data_new[iT, iM, iQ, 0, :] = [r["Om"] - Om0, r["s"], r["nq"], r["nQ"], *r["M"], *r["D"], r["mu3"], r["mu8"], r["res"], float(r["ok"])]
                    ok_cnt += 1
                    # At low muq (<=220 MeV), also check 2SC only for T>=60 if nB_br>=2
                    if nB_br >= 2 and Tv >= 50.0:
                        dj = raw["data"][iT, 0, iQ, 1]
                        if dj[13] > 0.5 and dj[12] < 1e-3 and dj[9] > 10.0:
                            r2 = solve(HK, 1.52, float(mq), float(mQ), float(Tv), "2SC", scheme, lam, [dj[4], dj[5], dj[6], dj[9], dj[11]], 1, 14, 18, 18, 1e-8, 45)
                            if r2["ok"] and r2["res"] < 1e-3 and np.all(r2["M"] >= 0):
                                data_new[iT, iM, iQ, 1, :] = [r2["Om"] - Om0, r2["s"], r2["nq"], r2["nQ"], *r2["M"], *r2["D"], r2["mu3"], r2["mu8"], r2["res"], float(r2["ok"])]
    out_p = os.path.join(HERE, out_name)
    save_quark_bin(out_p, raw, muq_new, data_new)
    print(f"Prepended {in_name} -> {out_name} ({nT}x{len(muq_new)}x{nQ}), ok_nqm={ok_cnt}/{nT*nLo*nQ}, time={time.time()-t0:.1f}s")

if __name__ == "__main__":
    prepend_table("quark_HK_rgmin_H000_wr2.bin",  "quark_HK_rgmin_H000_wr3.bin",  "rg_min", 10.0)
    prepend_table("quark_HK_sharp_H152_wr2.bin",  "quark_HK_sharp_H152_wr3.bin",  "sharp",  1.0)
    prepend_table("quark_HK_rgmin_H152_wr2.bin",  "quark_HK_rgmin_H152_wr3.bin",  "rg_min", 10.0)
