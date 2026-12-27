#!/usr/bin/env python3
"""
Electroweak gauge-boson friction suite (TopL + TopR + W, 9 bosonic EW d.o.f. +
12 fermionic top d.o.f.) for the Z_2-symmetric xSM using WallGo 1.1.2 and
WallGo's StandardModel QCD+EW leading-log 2->2 collision tensors.

Compares top-only vs TopL+TopR+W across:
  - Converged deflagrations: a2 = 0.90, 0.95 (both SU(2) g2 and W/Z-averaged
    g_eff^2 = g2^2 + gp^2/3, plus xi in {0, 20} gauge-invariance check at 0.95)
  - Undetermined / below Bodeker-Moore LO (dV/P_LO^SM < 1): a2 = 1.00, 1.015, 1.020
  - Above Bodeker-Moore LO (dV/P_LO^SM >= 1): a2 = 1.024, 1.028

Saves compact JSON to data/wallgo_ew_results.json.
"""
import csv
import json
import os
import time

from xsm_3deft import sm_xsm_msbar_at_MZ
from wallgo_runner import (
    DATA_DIR, DEFAULT_EW_COL_DIR, bodeker_moore_diagnostics,
    classify_steady_wall, run_wallgo_case,
)


def main():
    t0 = time.time()
    with open(os.path.join(DATA_DIR, "xsm_sweep.json")) as f:
        sweep = json.load(f)
    tn_map = {}
    for r in sweep:
        tn = (r.get("fj_exact") or {}).get("T_n")
        if tn is not None:
            tn_map[round(float(r["a2"]), 4)] = float(tn)
    fine_csv = os.path.join(DATA_DIR, "xsm_fine_turnover_smooth.csv")
    if os.path.exists(fine_csv):
        with open(fine_csv) as f:
            for fr in csv.DictReader(f):
                if fr.get("T_n"):
                    tn_map[round(float(fr["a2"]), 4)] = float(fr["T_n"])

    out_path = os.path.join(DATA_DIR, "wallgo_ew_results.json")
    out = {"points": [], "xi_check_a095": []}

    cases = [
        (0.90, "su2"),
        (0.95, "su2"),
        (0.95, "wz_avg"),
        (1.00, "su2"),
        (1.00, "wz_avg"),
        (1.015, "su2"),
        (1.020, "su2"),
        (1.020, "wz_avg"),
        (1.024, "su2"),
        (1.028, "su2"),
    ]
    for a2, wm in cases:
        Tn = tn_map.get(round(a2, 4))
        if Tn is None:
            print(f"a2={a2:.3f} [{wm}]: skipped (no T_n)", flush=True)
            continue
        pMZ = sm_xsm_msbar_at_MZ(125.0, a2, 1.0, one_loop_bsm=True)
        bm = bodeker_moore_diagnostics(pMZ, Tn, order="NNLO")
        res = run_wallgo_case(
            pMZ, Tn, mode="3d", order="NNLO", xi=0.0, N=11, M=15,
            include_offeq=True, col_dir=DEFAULT_EW_COL_DIR, check_deton=True,
            species="top_W", w_mass_mode=wm, err_tol=2e-3, max_iter=15, smoothing=0.3,
        )
        res["a2"] = a2
        res["bodeker_moore"] = bm
        res["steady_wall_status"] = classify_steady_wall(res, bm)
        out["points"].append(res)
        print(
            f"[top+W {wm:6s}] a2={a2:.3f} Tn={Tn:.2f} dV/PLO={bm['dV_over_P_LO_SM']:.3f}: "
            f"vw_LTE={res.get('vw_LTE')} vw_oe={res.get('vw_outofeq')} err={res.get('vw_err')} "
            f"type={res.get('solution_type')} deton={res.get('deton_vw')} "
            f"status={res['steady_wall_status']} lin1={res.get('lin_crit_1')} trunc={res.get('trunc_err')} ({res.get('runtime_s')}s)",
            flush=True,
        )
        with open(out_path, "w") as f:
            json.dump(out, f, indent=2)

    # Explicit xi-invariance check at a2 = 0.95 with TopL+TopR+W
    Tn95 = tn_map.get(0.95)
    if Tn95 is not None:
        pMZ95 = sm_xsm_msbar_at_MZ(125.0, 0.95, 1.0, one_loop_bsm=True)
        base95 = next((p for p in out["points"] if abs(p["a2"] - 0.95) < 1e-4 and p["w_mass_mode"] == "su2"), None)
        if base95 is not None:
            out["xi_check_a095"].append(base95)
        for xi in [1.0, 5.0, 20.0]:
            wx = run_wallgo_case(
                pMZ95, Tn95, mode="3d", order="NNLO", xi=xi, N=11, M=15,
                include_offeq=True, col_dir=DEFAULT_EW_COL_DIR, check_deton=False,
                species="top_W", w_mass_mode="su2", err_tol=2e-3, max_iter=15, smoothing=0.3,
            )
            wx["a2"] = 0.95
            out["xi_check_a095"].append(wx)
            print(
                f"[top+W a2=0.95 xi={xi:4.1f}] vw_LTE={wx.get('vw_LTE')} vw_oe={wx.get('vw_outofeq')} ({wx.get('runtime_s')}s)",
                flush=True,
            )
            with open(out_path, "w") as f:
                json.dump(out, f, indent=2)

    print(f"Saved {out_path} in {time.time() - t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
