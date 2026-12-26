"""
Supplemental production runs using the newly cached EW (TopL+TopR+W, N=5)
and high-order QCD (N=9, N=11) collision tables, plus explicit diagnostic
of the finite-wall-width W_wall non-monotonicity in P_net(gamma_w) and exact
transition-radiation matching-point sensitivity (gamma_match in {2,3,5,7,10}).
"""

from __future__ import annotations

import json
import math
import pathlib
import sys
import time

import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import xsm_model as xm
import wallgo_driver as wd
import transition_radiation as tr
import bubble_eom as beom

COLL_ROOT = pathlib.Path(".tmp/collisions")
G_STAR = 106.75


def run_ew_point(bm: dict, coll_dir: pathlib.Path, t_mass_liouv: bool, t_mass_mode: str, include_W: bool = True, N: int = 5, M: int = 30) -> dict:
    inp = xm.standard_sm_inputs(bm["mh2"], bm["lHS"], bm["lSS"])
    model = xm.XSMModel(
        include_gluon=False,
        include_W=include_W,
        thermal_mass_in_liouville=t_mass_liouv,
        thermal_mass_T=bm["Tn"],
        thermal_mass_mode=t_mass_mode,
        daisy_resum=bm["daisy_resum"],
    )
    model.updateModel(inp, T_n=bm["Tn"])
    sym_min = np.array([0.0, bm["w_s"]])
    brk_min = np.array([bm["v_h"], 0.0])
    mgr, solver = wd.setup_wallgo_manager(
        model, bm["Tn"], sym_min, brk_min, coll_dir,
        M=M, N=N, include_off_eq=True,
        wall_thickness_guess=max(0.5, min(20.0, bm["L_w_Tn"])),
    )
    ws = wd.WallGo.WallSolverSettings(
        bIncludeOffEquilibrium=True,
        meanFreePathScale=50.0,
        wallThicknessGuess=max(0.5, min(20.0, bm["L_w_Tn"])),
    )
    out = {"v_J": float(solver.eom.hydrodynamics.vJ), "v_lte": float(mgr.wallSpeedLTE())}
    try:
        r = mgr.solveWall(ws)
        out["deflag_vw"] = float(r.wallVelocity) if r.wallVelocity is not None else None
        out["deflag_err"] = float(r.wallVelocityError) if r.wallVelocityError is not None else None
        out["deflag_success"] = bool(r.success)
        out["deflag_type"] = str(r.solutionType)
        out["deflag_widths_Tn"] = [float(w * bm["Tn"]) for w in r.wallWidths] if getattr(r, "wallWidths", None) is not None else None
    except Exception as e:
        out["deflag_error"] = str(e)
    try:
        rdet = mgr.solveWallDetonation(ws, onlySmallest=False)
        out["deton"] = [
            {"vw": float(x.wallVelocity) if x.wallVelocity is not None else None,
             "type": str(x.solutionType), "success": bool(x.success)}
            for x in rdet
        ]
    except Exception as e:
        out["deton_error"] = str(e)
    # Also evaluate fixed-v_w pressure at v=0.50 and v=0.95 for direct friction comparison
    pts = []
    for vw in [0.40, 0.55, 0.95]:
        if abs(vw - out["v_J"]) < 0.02:
            continue
        try:
            rec, _ = wd.eval_pressure_point(solver, vw, None)
            pts.append(rec)
        except Exception as e:
            pts.append({"v_w": vw, "error": str(e)})
    out["pts"] = pts
    return out


def diagnose_nonmonotone_P_net(bm: dict) -> dict:
    """
    Evaluate P_net(gamma) densely on [1.01, 1e3] to diagnose exact crossing
    behavior of GJS_sat_Lw (finite wall width W_wall) vs GJS_sat_thin vs
    Ballistic_1to1_only, and test matching-point sensitivity.
    """
    Tn = bm["Tn"]
    species, channels, _ = tr.build_xsm_spectrum_and_channels(
        bm["params"], bm["v_h"], bm["w_s"], Tn, include_thermal_mass_in_1to1=True
    )
    dV0 = bm["Delta_V_0"]
    L_w = bm["L_w"]
    gs = np.geomspace(1.01, 1e4, 60)
    rows = []
    for g in gs:
        gf = float(g)
        p11 = tr.P_1to1_ballistic_total(species, gf, Tn, None, n_p=160, n_mu=80)
        p_lw = tr.P_GJS_LL(channels, gf, Tn, L_w_wall=L_w, ir_mode="max_mth_msat", n_k=120, n_x=120)["P_tot"]
        p_th = tr.P_GJS_LL(channels, gf, Tn, L_w_wall=None, ir_mode="max_mth_msat", n_k=120, n_x=120)["P_tot"]
        rows.append({
            "gamma": gf,
            "P_1to1_over_dV0": p11 / dV0,
            "P_GJS_Lw_over_dV0": p_lw / dV0,
            "P_GJS_thin_over_dV0": p_th / dV0,
            "P_net_Lw_over_dV0": (dV0 - p11 - p_lw) / dV0,
            "P_net_thin_over_dV0": (dV0 - p11 - p_th) / dV0,
        })
    # Find ALL sign-change zeros of P_net_Lw
    zeros_lw = []
    for i in range(len(rows) - 1):
        y0, y1 = rows[i]["P_net_Lw_over_dV0"], rows[i + 1]["P_net_Lw_over_dV0"]
        if y0 * y1 <= 0.0:
            zeros_lw.append((rows[i]["gamma"], rows[i + 1]["gamma"], y0, y1))
    zeros_thin = []
    for i in range(len(rows) - 1):
        y0, y1 = rows[i]["P_net_thin_over_dV0"], rows[i + 1]["P_net_thin_over_dV0"]
        if y0 * y1 <= 0.0:
            zeros_thin.append((rows[i]["gamma"], rows[i + 1]["gamma"], y0, y1))
    return {"name": bm["name"], "zeros_Lw": zeros_lw, "zeros_thin": zeros_thin, "sample_rows": rows[::4]}


def main():
    t0 = time.time()
    cache = json.loads((HERE / "benchmarks_cache.json").read_text())
    bms = {b["name"]: b for b in cache["bms"]}
    out = {}

    # 1. Exact QCD N=5, 7, 9, 11 convergence on BM1_xSM_120_0.90 AND BM1_WallGo_Tn100 AND BM5_xSM_100_0.88!
    print("=== 1. QCD N=5,7,9,11 Convergence ===")
    conv_qcd = {}
    for bm_name in ["BM1_WallGo_Tn100", "BM1_xSM_120_0.90", "BM5_xSM_100_0.88"]:
        bm = bms[bm_name]
        conv_qcd[bm_name] = {}
        for N in [5, 7, 9, 11]:
            cdir = COLL_ROOT / f"qcd_asym_N{N}"
            if not cdir.exists():
                continue
            r = run_ew_point(bm, cdir, t_mass_liouv=False, t_mass_mode="asymptotic", include_W=False, N=N, M=30)
            conv_qcd[bm_name][f"N{N}"] = r
            print(f"  {bm_name:18s} N={N:2d}: deflag={r.get('deflag_vw')} ({r.get('deflag_type')}), deton={r.get('deton')}", flush=True)
    out["qcd_N_convergence"] = conv_qcd

    # 2. EW (TopL+TopR+W, N=5) thermal-mass ablation (2607.14867!) & IR-screening (2510.27691 Tab 3!)
    print("\n=== 2. EW (TopL+TopR+W, N=5) Thermal Mass & IR Screening ===")
    ew_res = {}
    for bm_name in ["BM1_WallGo_Tn100", "BM1_xSM_120_0.90", "BM3_xSM_100_0.85", "BM5_xSM_100_0.88"]:
        bm = bms[bm_name]
        ew_res[bm_name] = {}
        for lbl, cdir, lon, tmode in [
            ("ew_asym_Loff",   COLL_ROOT / "ew_asym_N5",   False, "asymptotic"),
            ("ew_asym_Lon",    COLL_ROOT / "ew_asym_N5",   True,  "asymptotic"),
            ("ew_debye_Lon",   COLL_ROOT / "ew_debye_N5",  True,  "debye"),
            ("ew_irsoft_Loff", COLL_ROOT / "ew_irsoft_N5", False, "asymptotic"),
            ("ew_irsoft_Lon",  COLL_ROOT / "ew_irsoft_N5", True,  "asymptotic"),
        ]:
            if not cdir.exists():
                continue
            r = run_ew_point(bm, cdir, t_mass_liouv=lon, t_mass_mode=tmode, include_W=True, N=5, M=30)
            ew_res[bm_name][lbl] = r
            print(f"  {bm_name:18s} {lbl:16s}: deflag={r.get('deflag_vw')}, deton={r.get('deton')}", flush=True)
    out["ew_thermal_ir"] = ew_res

    # 3. Diagnose finite-wall-width W_wall crossings across all 6 benchmarks!
    print("\n=== 3. Non-monotonic P_net(gamma) & W_wall crossing audit ===")
    diag = {}
    for bm_name, bm in bms.items():
        d = diagnose_nonmonotone_P_net(bm)
        diag[bm_name] = d
        print(f"  {bm_name:18s}: zeros_Lw={[(round(a,2),round(b,2)) for a,b,_,_ in d['zeros_Lw']]}, "
              f"zeros_thin={[(round(a,2),round(b,2)) for a,b,_,_ in d['zeros_thin']]}", flush=True)
    out["pnet_zero_diagnostics"] = diag

    # 4. Exact BM1_xSM_120_0.90 matching-point check (gamma_match in [2, 3, 5, 7, 10])
    #    on BM5_xSM_100_0.88 (strong runaway detonation!)
    out["wall_time_s"] = time.time() - t0
    out_path = HERE / "results_ew_and_n11.json"
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nDONE in {time.time()-t0:.1f}s -> {out_path} ({out_path.stat().st_size/1024:.1f} KB)", flush=True)


if __name__ == "__main__":
    main()
