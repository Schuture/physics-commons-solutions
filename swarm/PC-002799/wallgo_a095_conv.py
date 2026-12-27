#!/usr/bin/env python3
"""
Converged-deflagration (a2 = 0.95, T_n = 114.44 GeV) gauge-invariance and
spectral-N / spatial-M convergence suite for WallGo 1.1.2 (PC-002799).

Complements wallgo_runner.py --conv-a2 1.00 (which hits a runaway wall where
only trunc_err varies) by verifying convergence and 3D EFT xi-invariance of
vw_LTE, vw_outofeq, lin_crit_1/2, trunc_err, and max_abs_deltaF on an actual
converged deflagration (vw_outofeq ~ 0.5900).
"""
import json
import os
import time

from xsm_3deft import sm_xsm_msbar_at_MZ
from wallgo_runner import run_wallgo_case, DATA_DIR, DEFAULT_QCD_ROOT, DEFAULT_EW_COL_DIR


def main():
    with open(os.path.join(DATA_DIR, "xsm_sweep.json")) as f:
        sweep = json.load(f)
    row = next(r for r in sweep if abs(r["a2"] - 0.95) < 1e-4)
    Tn = float(row["fj_exact"]["T_n"])
    pMZ = sm_xsm_msbar_at_MZ(row["Mh2"], row["a2"], row["b4"], one_loop_bsm=True)
    out_path = os.path.join(DATA_DIR, "wallgo_a095_conv_xi.json")
    qcd_dir = lambda n: os.path.join(DEFAULT_QCD_ROOT, f"qcd_N{n}")

    res = {
        "a2": 0.95,
        "Tn": Tn,
        "xi_check_3d": [],
        "convergence_N": [],
        "convergence_M": [],
        "ew_top_W_xi_check": [],
    }

    base = run_wallgo_case(pMZ, Tn, mode="3d", order="NNLO", xi=0.0, N=11, M=30, include_offeq=True, col_dir=qcd_dir(11), check_deton=False)
    print(f"[base xi=0 N=11 M=30] vw_LTE={base.get('vw_LTE')} vw_oe={base.get('vw_outofeq')} "
          f"trunc={base.get('trunc_err')} lin1={base.get('lin_crit_1')} ({base.get('runtime_s')}s)", flush=True)
    res["xi_check_3d"].append(base)
    res["convergence_N"].append(base)
    res["convergence_M"].append(base)

    for xi in [1.0, 5.0, 20.0]:
        wx = run_wallgo_case(pMZ, Tn, mode="3d", order="NNLO", xi=xi, N=11, M=30, include_offeq=True, col_dir=qcd_dir(11), check_deton=False)
        print(f"[3D xi={xi:4.1f}] vw_LTE={wx.get('vw_LTE')} vw_oe={wx.get('vw_outofeq')} "
              f"trunc={wx.get('trunc_err')} ({wx.get('runtime_s')}s)", flush=True)
        res["xi_check_3d"].append(wx)
        with open(out_path, "w") as f:
            json.dump(res, f, indent=2)

    for N_t in [5, 7, 15]:
        if not os.path.isdir(qcd_dir(N_t)):
            continue
        wn = run_wallgo_case(pMZ, Tn, mode="3d", order="NNLO", xi=0.0, N=N_t, M=30, include_offeq=True, col_dir=qcd_dir(N_t), check_deton=False)
        print(f"[conv N={N_t:2d}] vw_oe={wn.get('vw_outofeq')} trunc={wn.get('trunc_err')} "
              f"lin1={wn.get('lin_crit_1')} lin2={wn.get('lin_crit_2')} ({wn.get('runtime_s')}s)", flush=True)
        res["convergence_N"].append(wn)
        with open(out_path, "w") as f:
            json.dump(res, f, indent=2)

    for M_t in [15, 50]:
        wm = run_wallgo_case(pMZ, Tn, mode="3d", order="NNLO", xi=0.0, N=11, M=M_t, include_offeq=True, col_dir=qcd_dir(11), check_deton=False)
        print(f"[conv M={M_t:2d}] vw_oe={wm.get('vw_outofeq')} trunc={wm.get('trunc_err')} "
              f"lin1={wm.get('lin_crit_1')} eom={wm.get('eom_resid')} ({wm.get('runtime_s')}s)", flush=True)
        res["convergence_M"].append(wm)
        with open(out_path, "w") as f:
            json.dump(res, f, indent=2)

    res["convergence_N"].sort(key=lambda r: r["N"])
    res["convergence_M"].sort(key=lambda r: r["M"])
    with open(out_path, "w") as f:
        json.dump(res, f, indent=2)
    print(f"Saved {out_path}", flush=True)


if __name__ == "__main__":
    t0 = time.time()
    main()
    print(f"Total runtime: {time.time() - t0:.1f}s", flush=True)
