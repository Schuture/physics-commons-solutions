"""Repair/refine widened NJL quark lookup tables (`*_w.bin` -> `*_wr2.bin`):
1. Build HK rg_min H/G=0.00 table on fine mu_q grid (step 10 MeV on [240, 440], step 4 MeV on
   [440, 520] MeV across strange-quark chiral restoration; fails=0) directly without requiring
   an intermediate H000_w.bin file.
2. Repair skipped/unconverged negative-mu_Q CFL (b=2) points at mu_Q in [-240, -140] MeV in
   quark_HK_sharp_H152_w.bin and quark_HK_rgmin_H152_w.bin via neighbor warm-start continuation
   in (+mu_Q, +mu_q, +T, -T) (eliminating any undocumented *_wr.bin intermediate step).
3. Repair missing low-T 2SC (b=1) points at T=0, 2, 5, 10 MeV using warm-started downward
   continuation from T=20 MeV (with T=0 solved via T=0.5 MeV continuation to avoid the zero-T
   blue-quark Fermi step), writing quark_HK_*_wr2.bin for prepend_low_muq.py.
"""
import os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from njl_api import HK, solve, vacuum
from unified_eos import _load_quark_bin

T_STD = np.array([0., 2., 5., 10., 20., 30., 40., 50., 60., 70., 80., 90., 100.])
MUQ_WIDE = np.array([
    -360., -320., -280., -240., -200., -160., -140.,
    -120., -100., -80., -60., -40., -20., 0., 20., 40., 60., 80., 100., 120., 140., 160.,
])


def save_quark_bin(path, raw_dict, data):
    with open(path, "wb") as f:
        hdr = np.array([raw_dict["nT"], raw_dict["nmuq"], raw_dict["nmuQ"], raw_dict["nbranch"]], dtype=np.int32)
        hdr.tofile(f)
        np.array([raw_dict["Om_vac"]], dtype=np.float64).tofile(f)
        np.asarray(raw_dict["T"], dtype=np.float64).tofile(f)
        np.asarray(raw_dict["muq"], dtype=np.float64).tofile(f)
        np.asarray(raw_dict["muQ"], dtype=np.float64).tofile(f)
        np.asarray(data, dtype=np.float64).tofile(f)


def rebuild_rg0_fine(out_name="quark_HK_rgmin_H000_wr2.bin"):
    t0 = time.time()
    Om0, _ = vacuum(HK, "rg_min", 10.0)
    T_arr = T_STD.copy()
    muQ_arr = MUQ_WIDE.copy()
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
                    r2 = solve(HK, 0.0, float(mq), float(mQ), T_eff, "NQM", "rg_min", 10.0, [20., 20., 400.], 1, 14, 18, 18, 1e-9, 50)
                    if r2["ok"] and r2["res"] < r["res"] and np.all(r2["M"] >= 0):
                        r = r2
                if T == 0.0:
                    r0 = solve(HK, 0.0, float(mq), float(mQ), 0.0, "NQM", "rg_min", 10.0, r["M"].tolist(), 1, 14, 18, 18, 1e-9, 45)
                    if r0["ok"] and r0["res"] < 1e-4 and np.all(r0["M"] >= 0):
                        r = r0
                    else:
                        r["s"] = 0.0
                if r["ok"] and r["res"] < 1e-3 and np.all(r["M"] >= 0):
                    prev = r["M"].tolist()
                    row = [r["Om"] - Om0, r["s"], r["nq"], r["nQ"], *r["M"], *r["D"], r["mu3"], r["mu8"], r["res"], float(r["ok"])]
                    data[iT, iM, iQ, 0, :] = row
                else:
                    fails += 1
                    data[iT, iM, iQ, 0, 12] = r["res"]
                    data[iT, iM, iQ, 0, 13] = 0.0
    out_d = dict(nT=nT, nmuq=nM, nmuQ=nQ, nbranch=1, Om_vac=Om0, T=T_arr, muq=muq_arr, muQ=muQ_arr)
    out_p = os.path.join(HERE, out_name)
    save_quark_bin(out_p, out_d, data)
    print(f"Rebuilt {out_p} ({nT}x{nM}x{nQ}), fails={fails}, time={time.time()-t0:.1f}s")


def repair_cfl_extended(data, raw, scheme, lam):
    """Repair skipped/unconverged negative-muQ CFL points (muQ in [-240, -140]) from neighbors."""
    t0 = time.time()
    Om0 = raw["Om_vac"]
    T_arr, muq_arr, muQ_arr = raw["T"], raw["muq"], raw["muQ"]
    repaired = 0
    for _pass in range(2):
        got = 0
        for iT in range(len(T_arr)):
            Tv = float(T_arr[iT])
            if Tv > 92.0:
                continue
            for iM in range(len(muq_arr) - 1, -1, -1):
                mq = float(muq_arr[iM])
                if mq < 280.0:
                    continue
                for iQ in range(len(muQ_arr) - 1, -1, -1):
                    mQ = float(muQ_arr[iQ])
                    if mQ < -245.0 or mQ >= -120.0:
                        continue
                    d = data[iT, iM, iQ, 2]
                    ok = (d[13] > 0.5) and (d[12] < 1e-3) and np.isfinite(d[0]) and np.all(d[7:10] > 5.0)
                    if ok:
                        continue
                    # Only retry skipped points (res>500) or stalled low-T boundary points (T<=30)
                    if d[12] < 500.0 and Tv > 30.0:
                        continue
                    seeds = []
                    for (jT, jM, jQ) in [(iT, iM, iQ + 1), (iT, iM + 1, iQ), (iT + 1, iM, iQ), (iT - 1, iM, iQ)]:
                        if 0 <= jT < len(T_arr) and 0 <= jM < len(muq_arr) and 0 <= jQ < len(muQ_arr):
                            dj = data[jT, jM, jQ, 2]
                            if (dj[13] > 0.5) and (dj[12] < 1e-3) and np.isfinite(dj[0]) and np.all(dj[7:10] > 20.0):
                                seeds.append([dj[4], dj[5], dj[6], dj[7], dj[8], dj[9], dj[10], dj[11]])
                                break
                    if not seeds:
                        continue
                    T_try = 0.5 if Tv == 0.0 else Tv
                    r = solve(HK, 1.52, mq, mQ, T_try, "CFL", scheme, lam, seeds[0], 1, 10, 14, 14, 1e-6, 18)
                    if r["ok"] and r["res"] < 1e-3 and np.all(r["M"] >= 0) and np.all(r["D"] > 5.0):
                        if Tv == 0.0:
                            r0 = solve(HK, 1.52, mq, mQ, 0.0, "CFL", scheme, lam, [*r["M"], *r["D"], r["mu3"], r["mu8"]], 1, 10, 14, 14, 1e-6, 18)
                            if r0["ok"] and r0["res"] < 1e-3 and np.all(r0["M"] >= 0) and np.all(r0["D"] > 5.0):
                                r = r0
                            else:
                                r["s"] = 0.0
                        data[iT, iM, iQ, 2, :] = [r["Om"] - Om0, r["s"], r["nq"], r["nQ"], *r["M"], *r["D"], r["mu3"], r["mu8"], r["res"], float(r["ok"])]
                        repaired += 1
                        got += 1
        if got == 0:
            break
    print(f"  Repaired extended CFL ({scheme}): repaired={repaired}, time={time.time()-t0:.1f}s")
    return data


def repair_paired_table(in_name, out_name, scheme, lam):
    t0 = time.time()
    in_path = os.path.join(HERE, in_name)
    if not os.path.exists(in_path) and in_name.endswith("_w.bin"):
        alt = in_path[:-6] + "_wr.bin"
        if os.path.exists(alt):
            in_path = alt
    raw = _load_quark_bin(in_path)
    data = raw["data"].copy()
    Om0 = raw["Om_vac"]
    T_arr, muq_arr, muQ_arr = raw["T"], raw["muq"], raw["muQ"]

    # Pass 1: repair skipped/unconverged negative-muQ CFL points from extend_muQ.c
    data = repair_cfl_extended(data, raw, scheme, lam)

    # Pass 2: warm-start downward from higher converged T (T=20 -> 10 -> 5 -> 2 -> 0) for b=1 (2SC)
    repaired = 0
    still_bad = 0
    low_T_idxs = [i for i, Tv in enumerate(T_arr) if Tv <= 15.0]
    for iQ, mQ in enumerate(muQ_arr):
        for iM, mq in enumerate(muq_arr):
            for iT in sorted(low_T_idxs, reverse=True):
                d = data[iT, iM, iQ, 1]
                ok = (d[13] > 0.5) and (d[12] < 1e-3) and np.isfinite(d[0]) and (d[4] >= 0)
                if ok:
                    continue
                seed = None
                for jT in range(iT + 1, len(T_arr)):
                    dj = data[jT, iM, iQ, 1]
                    if (dj[13] > 0.5) and (dj[12] < 1e-3) and np.isfinite(dj[0]) and dj[9] > 10.0:
                        seed = [dj[4], dj[5], dj[6], dj[9], dj[11]]
                        break
                if seed is None:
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
    f_after = int(np.sum(~((data[..., 1, 13] > 0.5) & (data[..., 1, 12] < 1e-2))))
    print(f"Repaired {in_name} -> {out_name}: 2SC repaired={repaired}, still_bad={still_bad}, 2SC fails {f_before}->{f_after}, time={time.time()-t0:.1f}s")


if __name__ == "__main__":
    rebuild_rg0_fine()
    repair_paired_table("quark_HK_sharp_H152_w.bin", "quark_HK_sharp_H152_wr2.bin", "sharp", 1.0)
    repair_paired_table("quark_HK_rgmin_H152_w.bin", "quark_HK_rgmin_H152_wr2.bin", "rg_min", 10.0)
