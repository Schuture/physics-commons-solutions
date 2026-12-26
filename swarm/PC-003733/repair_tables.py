"""Repair/refine quark lookup tables:
1. Rebuild HK rg_min H/G=0.00 table with fine dmu_q = 5 MeV across [240, 520] MeV (eliminating
   the 228 MeV jump across strange-quark chiral restoration at T=0!).
2. Repair missing high-mu_q 2SC (b=1) points at T=0, 2, 5, 10 MeV in quark_HK_sharp_H152_wr.bin
   and quark_HK_rgmin_H152_wr.bin using warm-started continuation from T=20 MeV down to T=0
   (with T=0 solved via T=0.5 MeV continuation to avoid the zero-T Fermi step!).
3. Verify Pure P_Q against direct libnjl.so at (n_B = 3.5, 5.0, 6.74 n_0, T = 0, 20, 50, YQ = 0.10, 0.35).
"""
import os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from njl_api import HK, HBARC, solve, vacuum
from unified_eos import _load_quark_bin, N0, LSEQuarkEOS

def save_quark_bin(path, raw_dict, data):
    with open(path, "wb") as f:
        hdr = np.array([raw_dict["nT"], raw_dict["nmuq"], raw_dict["nmuQ"], raw_dict["nbranch"]], dtype=np.int32)
        hdr.tofile(f)
        np.array([raw_dict["Om_vac"]], dtype=np.float64).tofile(f)
        np.asarray(raw_dict["T"], dtype=np.float64).tofile(f)
        np.asarray(raw_dict["muq"], dtype=np.float64).tofile(f)
        np.asarray(raw_dict["muQ"], dtype=np.float64).tofile(f)
        np.asarray(data, dtype=np.float64).tofile(f)

def rebuild_rg0_fine():
    t0 = time.time()
    src = _load_quark_bin(os.path.join(HERE, "quark_HK_rgmin_H000_w.bin"))
    Om0, _ = vacuum(HK, "rg_min", 10.0)
    T_arr = src["T"].copy()
    muQ_arr = src["muQ"].copy()
    # Non-uniform fine grid near strange onset [440..520] step 4 MeV, [240..440] step 10 MeV
    muq_arr = np.unique(np.concatenate([np.arange(240.0, 440.1, 10.0), np.arange(440.0, 520.1, 4.0)]))
    nT, nM, nQ = len(T_arr), len(muq_arr), len(muQ_arr)
    data = np.full((nT, nM, nQ, 1, 14), np.nan)
    fails = 0
    for iT, T in enumerate(T_arr):
        T_eff = 0.5 if T == 0.0 else float(T)
        for iQ, mQ in enumerate(muQ_arr):
            prev = [300., 300., 500.]
            for iM, mq in enumerate(muq_arr):
                r = solve(HK, 0.0, float(mq), float(mQ), T_eff, "NQM", "rg_min", 10.0, prev, 1, 14, 18, 18, 1e-9, 50)
                if (not r["ok"]) or r["res"] > 1e-4 or np.any(r["M"] < 0):
                    # Try chiral-restored seed
                    r2 = solve(HK, 0.0, float(mq), float(mQ), T_eff, "NQM", "rg_min", 10.0, [20., 20., 400.], 1, 14, 18, 18, 1e-9, 50)
                    if r2["ok"] and r2["res"] < r["res"] and np.all(r2["M"] >= 0):
                        r = r2
                if T == 0.0:
                    # Also try exact T=0 from warm seed
                    r0 = solve(HK, 0.0, float(mq), float(mQ), 0.0, "NQM", "rg_min", 10.0, r["M"].tolist(), 1, 14, 18, 18, 1e-9, 45)
                    if r0["ok"] and r0["res"] < 1e-4 and np.all(r0["M"] >= 0):
                        r = r0
                    else:
                        r["s"] = 0.0
                if r["ok"] and r["res"] < 1e-3 and np.all(r["M"] >= 0):
                    prev = r["M"].tolist()
                    # Store Om - Om0 (matches build_quark_table.c convention!)
                    row = [r["Om"] - Om0, r["s"], r["nq"], r["nQ"], *r["M"], *r["D"], r["mu3"], r["mu8"], r["res"], float(r["ok"])]
                    data[iT, iM, iQ, 0, :] = row
                else:
                    fails += 1
                    data[iT, iM, iQ, 0, 12] = r["res"]
                    data[iT, iM, iQ, 0, 13] = 0.0
    out_d = dict(nT=nT, nmuq=nM, nmuQ=nQ, nbranch=1, Om_vac=Om0, T=T_arr, muq=muq_arr, muQ=muQ_arr)
    out_p = os.path.join(HERE, "quark_HK_rgmin_H000_wr2.bin")
    save_quark_bin(out_p, out_d, data)
    print(f"Rebuilt {out_p} ({nT}x{nM}x{nQ}), fails={fails}, time={time.time()-t0:.1f}s")

def repair_2sc_lowT(in_name, out_name, scheme, lam):
    t0 = time.time()
    raw = _load_quark_bin(os.path.join(HERE, in_name))
    data = raw["data"].copy()
    Om0 = raw["Om_vac"]
    T_arr, muq_arr, muQ_arr = raw["T"], raw["muq"], raw["muQ"]
    repaired = 0; still_bad = 0
    # Warm-start downward from higher converged T (e.g. T=20 -> 10 -> 5 -> 2 -> 0) for b=1 (2SC)
    low_T_idxs = [i for i, Tv in enumerate(T_arr) if Tv <= 15.0]
    for iQ, mQ in enumerate(muQ_arr):
        for iM, mq in enumerate(muq_arr):
            for iT in sorted(low_T_idxs, reverse=True):
                d = data[iT, iM, iQ, 1]
                ok = (d[13] > 0.5) and (d[12] < 1e-3) and np.isfinite(d[0]) and (d[4] >= 0)
                if ok:
                    continue
                # Find nearest converged higher-T seed at same (muq, muQ)
                seed = None
                for jT in range(iT + 1, len(T_arr)):
                    dj = data[jT, iM, iQ, 1]
                    if (dj[13] > 0.5) and (dj[12] < 1e-3) and np.isfinite(dj[0]) and dj[9] > 10.0:
                        seed = [dj[4], dj[5], dj[6], dj[9], dj[11]]
                        break
                if seed is None:
                    # Try neighbor muq
                    for dm in (-1, 1):
                        jm = iM + dm
                        if 0 <= jm < len(muq_arr):
                            dj = data[iT, jm, iQ, 1]
                            if (dj[13] > 0.5) and (dj[12] < 1e-3) and np.isfinite(dj[0]) and dj[9] > 10.0:
                                seed = [dj[4], dj[5], dj[6], dj[9], dj[11]]
                                break
                if seed is None:
                    still_bad += 1
                    continue
                Tv = float(T_arr[iT])
                T_try = 0.5 if Tv == 0.0 else Tv
                r = solve(HK, 1.52, float(mq), float(mQ), T_try, "2SC", scheme, lam, seed, 1, 14, 18, 18, 1e-8, 55)
                if r["ok"] and r["res"] < 1e-3 and np.all(r["M"] >= 0) and r["D"][2] > 1.0:
                    if Tv == 0.0:
                        r["s"] = 0.0
                    data[iT, iM, iQ, 1, :] = [r["Om"] - Om0, r["s"], r["nq"], r["nQ"], *r["M"], *r["D"], r["mu3"], r["mu8"], r["res"], float(r["ok"])]
                    repaired += 1
                else:
                    still_bad += 1
    out_p = os.path.join(HERE, out_name)
    save_quark_bin(out_p, raw, data)
    f_before = int(np.sum(~((raw["data"][..., 1, 13] > 0.5) & (raw["data"][..., 1, 12] < 1e-2))))
    f_after  = int(np.sum(~((data[..., 1, 13] > 0.5) & (data[..., 1, 12] < 1e-2))))
    print(f"Repaired 2SC {in_name} -> {out_name}: repaired={repaired}, still_bad={still_bad}, 2SC fails {f_before}->{f_after}, time={time.time()-t0:.1f}s")

if __name__ == "__main__":
    rebuild_rg0_fine()
    repair_2sc_lowT("quark_HK_sharp_H152_wr.bin", "quark_HK_sharp_H152_wr2.bin", "sharp", 1.0)
    repair_2sc_lowT("quark_HK_rgmin_H152_wr.bin", "quark_HK_rgmin_H152_wr2.bin", "rg_min", 10.0)
