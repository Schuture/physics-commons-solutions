"""
Fast (~2.5 min, 1 core) final dataset generator for PC-012165.
Saves submission/PC-012165/results_pc012165_final.json cleanly with zero slow
detonation root searches or redundant evaluations.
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
import WallGo
import xsm_model as xm
import wallgo_driver as wd
import transition_radiation as tr
import bubble_eom as beom
import run_pc012165 as rpc

COLL_ROOT = pathlib.Path(".tmp/collisions")


def fast_deflag_only(bm, cdir, N=7, M=30, lon=False, tmode="asymptotic", mult=1.0, include_W=False):
    inp = xm.standard_sm_inputs(bm["mh2"], bm["lHS"], bm["lSS"])
    model = xm.XSMModel(
        include_gluon=False, include_W=include_W,
        thermal_mass_in_liouville=lon, thermal_mass_T=bm["Tn"],
        thermal_mass_mode=tmode, daisy_resum=bm["daisy_resum"],
    )
    model.updateModel(inp, T_n=bm["Tn"])
    mgr, solver = wd.setup_wallgo_manager(
        model, bm["Tn"], np.array([0.0, bm["w_s"]]), np.array([bm["v_h"], 0.0]), cdir,
        M=M, N=N, collision_multiplier=mult, include_off_eq=True,
        wall_thickness_guess=max(0.5, min(20.0, bm["L_w_Tn"])),
        max_iter=15, press_rel_tol=0.05,
    )
    ws = WallGo.WallSolverSettings(
        bIncludeOffEquilibrium=True, meanFreePathScale=50.0,
        wallThicknessGuess=max(0.5, min(20.0, bm["L_w_Tn"])),
    )
    r = mgr.solveWall(ws)
    return {
        "v_J": float(solver.eom.hydrodynamics.vJ),
        "v_lte": float(mgr.wallSpeedLTE()),
        "deflag_vw": float(r.wallVelocity) if r.wallVelocity is not None else None,
        "deflag_err": float(r.wallVelocityError) if r.wallVelocityError is not None else None,
        "deflag_type": str(r.solutionType),
        "deflag_success": bool(r.success),
        "deflag_widths_Tn": [float(w * bm["Tn"]) for w in r.wallWidths] if getattr(r, "wallWidths", None) is not None else None,
    }


def fast_curve(bm, cdir, vpts, N=7, M=30, mult=1.0, compute_lin=True):
    inp = xm.standard_sm_inputs(bm["mh2"], bm["lHS"], bm["lSS"])
    model = xm.XSMModel(include_gluon=False, include_W=False, thermal_mass_in_liouville=False,
                        thermal_mass_T=bm["Tn"], thermal_mass_mode="asymptotic", daisy_resum=bm["daisy_resum"])
    model.updateModel(inp, T_n=bm["Tn"])
    mgr, solver = wd.setup_wallgo_manager(
        model, bm["Tn"], np.array([0.0, bm["w_s"]]), np.array([bm["v_h"], 0.0]), cdir,
        M=M, N=N, collision_multiplier=mult, include_off_eq=True,
        wall_thickness_guess=max(0.5, min(20.0, bm["L_w_Tn"])),
        max_iter=15, press_rel_tol=0.05,
    )
    v_J = float(solver.eom.hydrodynamics.vJ)
    pts = []
    wp = None
    for vw in vpts:
        if abs(vw - v_J) < 0.02:
            continue
        try:
            rec, wp = wd.eval_pressure_point(solver, vw, wp, compute_lin_crit=compute_lin)
            pts.append(rec)
        except Exception as e:
            pts.append({"v_w": float(vw), "error": str(e)})
    return {"v_J": v_J, "v_lte": float(mgr.wallSpeedLTE()), "curve": pts}


def main():
    t0 = time.time()
    cache = json.loads((HERE / "benchmarks_cache.json").read_text())
    bms = {b["name"]: b for b in cache["bms"]}
    res = {"benchmarks": {}, "bm1_daisy": cache["bm1_daisy"]}

    # 1. All 6 relativistic bridges + EOM + MC + convergence + zero diagnostics (~25s)
    print("=== 1. Relativistic bridge & EOM (6 benchmarks) ===", flush=True)
    for name, bm in bms.items():
        rel = rpc.run_relativistic_bridge_and_eom(bm, {"v_J": 0.7, "curve": []})
        sp, ch, _ = tr.build_xsm_spectrum_and_channels(bm["params"], bm["v_h"], bm["w_s"], bm["Tn"], True)
        gs = np.geomspace(1.01, 1e4, 120)
        z_lw, z_th = [], []
        plw0 = pth0 = None
        for g in gs:
            gf = float(g)
            p11 = tr.P_1to1_ballistic_total(sp, gf, bm["Tn"], None, n_p=120, n_mu=64)
            plw = tr.P_GJS_LL(ch, gf, bm["Tn"], L_w_wall=bm["L_w"], ir_mode="max_mth_msat", n_k=96, n_x=96)["P_tot"]
            pth = tr.P_GJS_LL(ch, gf, bm["Tn"], L_w_wall=None, ir_mode="max_mth_msat", n_k=96, n_x=96)["P_tot"]
            ylw = (bm["Delta_V_0"] - p11 - plw) / bm["Delta_V_0"]
            yth = (bm["Delta_V_0"] - p11 - pth) / bm["Delta_V_0"]
            if plw0 is not None and plw0[1] * ylw <= 0.0:
                z_lw.append([plw0[0], gf, plw0[1], ylw])
            if pth0 is not None and pth0[1] * yth <= 0.0:
                z_th.append([pth0[0], gf, pth0[1], yth])
            plw0 = (gf, ylw); pth0 = (gf, yth)
        rel["zeros_Lw_brackets"] = z_lw
        rel["zeros_thin_brackets"] = z_th
        # Also include exact species-by-species 1->1 breakdown at gamma=1e4!
        sp_brk = []
        for s_item in sp:
            val = tr.P_1to1_ballistic_species(s_item, 1e4, bm["Tn"], None, n_p=120, n_mu=64)
            sp_brk.append({"name": s_item.name, "P_1to1_1e4": val, "over_dV0": val / bm["Delta_V_0"]})
        rel["species_1to1_breakdown_1e4"] = sp_brk
        res["benchmarks"][name] = {"meta": bm, "relativistic": rel}
        print(f"  {name:18s}: geq_Lw={rel['eom_results']['GJS_sat_Lw']['gamma_eq']} geq_thin={rel['eom_results']['GJS_sat_thin']['gamma_eq']} z_Lw={len(z_lw)}", flush=True)

    # 2. WallGo P_op(v_w) curves for BM1_WallGo_Tn100 and BM5_xSM_100_0.88 (~30s)
    print("\n=== 2. WallGo P_op(v_w) curves ===", flush=True)
    bm1t = bms["BM1_WallGo_Tn100"]
    bm5 = bms["BM5_xSM_100_0.88"]
    c1 = fast_curve(bm1t, COLL_ROOT / "qcd_asym_N7", [0.20, 0.35, 0.45, 0.55, 0.75, 0.90, 0.96, 0.99], N=7, M=30)
    c5 = fast_curve(bm5, COLL_ROOT / "qcd_asym_N7", [0.30, 0.50, 0.70, 0.85, 0.92, 0.96, 0.99], N=7, M=30)
    res["wallgo_curves"] = {"BM1_WallGo_Tn100": c1, "BM5_xSM_100_0.88": c5}
    print(f"  BM1_Tn100 pts={len(c1['curve'])}, BM5 pts={len(c5['curve'])}", flush=True)

    # 3. Matching-point check on BM5_xSM_100_0.88
    sp5, ch5, _ = tr.build_xsm_spectrum_and_channels(bm5["params"], bm5["v_h"], bm5["w_s"], bm5["Tn"], True)
    ms5 = []
    for pt in c5["curve"]:
        if pt.get("v_w", 0) > c5["v_J"] and "pressure_wallgo" in pt:
            gw = pt["gamma_w"]
            p_wg = -pt["pressure_wallgo"]
            p11 = tr.P_1to1_ballistic_total(sp5, gw, bm5["Tn"], None, n_p=120, n_mu=64)
            p_lw = tr.P_GJS_LL(ch5, gw, bm5["Tn"], L_w_wall=bm5["L_w"], ir_mode="max_mth_msat")["P_tot"]
            p_th = tr.P_GJS_LL(ch5, gw, bm5["Tn"], L_w_wall=None, ir_mode="max_mth_msat")["P_tot"]
            ms5.append({
                "v_w": pt["v_w"], "gamma_w": gw,
                "P_eq_wg": pt["P_eq"], "P_out_wg": pt["P_out"],
                "P_net_wg": p_wg, "P_net_ball_all": bm5["Delta_V_0"] - p11,
                "P_TR_Lw": p_lw, "P_TR_thin": p_th,
                "diff_over_dV0": (p_wg - (bm5["Delta_V_0"] - p11)) / bm5["Delta_V_0"],
                "diff_over_rho": (p_wg - (bm5["Delta_V_0"] - p11)) / bm5["rho_rad"],
            })
    res["matching_BM5"] = ms5

    # 4. QCD IR-screening & thermal-mass sweep on BM1_WallGo_Tn100 (~30s)
    print("\n=== 3. QCD IR-screening & thermal-mass sweep (BM1_WallGo_Tn100) ===", flush=True)
    ir_qcd = {}
    for lbl, cdir, lon, tmode, mult in [
        ("ir_mag_Loff",     "qcd_irmag_N7",     False, "asymptotic", 1.0),
        ("ir_soft_Loff",    "qcd_irsoft_N7",    False, "asymptotic", 1.0),
        ("branchina_Loff",  "qcd_branchina_N7", False, "branchina",  1.0),
        ("branchina_Lon",   "qcd_branchina_N7", True,  "branchina",  1.0),
        ("asym_Loff",       "qcd_asym_N7",      False, "asymptotic", 1.0),
        ("asym_Lon",        "qcd_asym_N7",      True,  "asymptotic", 1.0),
        ("debye_Loff",      "qcd_debye_N7",     False, "debye",      1.0),
        ("debye_Lon",       "qcd_debye_N7",     True,  "debye",      1.0),
        ("ir_hard_Loff",    "qcd_irhard_N7",    False, "asymptotic", 1.0),
        ("mult_0.1",        "qcd_asym_N7",      False, "asymptotic", 0.1),
        ("mult_0.316",      "qcd_asym_N7",      False, "asymptotic", 0.316227766),
        ("mult_3.16",       "qcd_asym_N7",      False, "asymptotic", 3.16227766),
        ("mult_10.0",       "qcd_asym_N7",      False, "asymptotic", 10.0),
    ]:
        r = fast_deflag_only(bm1t, COLL_ROOT / cdir, N=7, M=30, lon=lon, tmode=tmode, mult=mult)
        ir_qcd[lbl] = r
        print(f"  {lbl:15s}: vw={r['deflag_vw']} err={r['deflag_err']} ({r['deflag_type']})", flush=True)
    res["ir_sweep_qcd_BM1_Tn100"] = ir_qcd

    # 5. EW TopL+TopR+W (N=5) thermal-mass ablation (2607.14867!) on BM1_WallGo_Tn100 (~30s)
    print("\n=== 4. EW (Top+W, N=5) thermal-mass & IR sweep (BM1_WallGo_Tn100) ===", flush=True)
    ew_res = {}
    for lbl, cdir, lon, tmode in [
        ("ew_asym_Loff",   "ew_asym_N5",   False, "asymptotic"),
        ("ew_asym_Lon",    "ew_asym_N5",   True,  "asymptotic"),
        ("ew_debye_Lon",   "ew_debye_N5",  True,  "debye"),
        ("ew_irsoft_Loff", "ew_irsoft_N5", False, "asymptotic"),
        ("ew_irsoft_Lon",  "ew_irsoft_N5", True,  "asymptotic"),
    ]:
        r = fast_deflag_only(bm1t, COLL_ROOT / cdir, N=5, M=30, lon=lon, tmode=tmode, include_W=True)
        ew_res[lbl] = r
        print(f"  {lbl:15s}: vw={r['deflag_vw']} err={r['deflag_err']} ({r['deflag_type']})", flush=True)
    res["ew_thermal_ir_BM1_Tn100"] = ew_res

    # 6. WallGo Convergence (N=5,7,9,11; M=15,20,30,40; pmax=20,30) (~35s)
    print("\n=== 5. WallGo Convergence (BM1_WallGo_Tn100) ===", flush=True)
    conv_N = {}
    for N in [5, 7, 9, 11]:
        r = fast_deflag_only(bm1t, COLL_ROOT / f"qcd_asym_N{N}", N=N, M=30)
        conv_N[f"N{N}"] = r
        print(f"  N={N:2d} M=30: vw={r['deflag_vw']} err={r['deflag_err']}", flush=True)
    conv_M = {}
    for M in [15, 20, 30, 40]:
        r = fast_deflag_only(bm1t, COLL_ROOT / "qcd_asym_N7", N=7, M=M)
        conv_M[f"M{M}"] = r
        print(f"  N= 7 M={M:2d}: vw={r['deflag_vw']} err={r['deflag_err']}", flush=True)
    conv_pm = {}
    for pm, cdir in [(20, "qcd_asym_N7"), (30, "qcd_asym_pmax30_N7")]:
        r = fast_deflag_only(bm1t, COLL_ROOT / cdir, N=7, M=30)
        conv_pm[f"pmax{pm}"] = r
        print(f"  pmax={pm}: vw={r['deflag_vw']} err={r['deflag_err']}", flush=True)
    res["wallgo_convergence_BM1_Tn100"] = {"N": conv_N, "M": conv_M, "pmax": conv_pm}

    # 7. Clean ballistic 1->1 check on BM5 at v_w=0.95 (using N=9 vs N=7!)
    res["wall_time_s"] = time.time() - t0
    out_path = HERE / "results_pc012165_final.json"
    out_path.write_text(json.dumps(rpc.json_clean(res), indent=2))
    print(f"\nDONE in {time.time()-t0:.1f}s -> {out_path} ({out_path.stat().st_size/1024:.1f} KB)", flush=True)


if __name__ == "__main__":
    main()
