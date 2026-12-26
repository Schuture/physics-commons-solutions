"""
Fast, complete data builder for PC-012165 (no slow solveWallDetonation sweeps!):
Saves ALL exact curves, IR-screening sweeps, EW Top+W thermal-mass ablation,
ballistic 1->1 limit check, matching-point sensitivity, P_net(gamma) non-monotonicity
audit, WKB flags, and full convergence tables (N=5,7,9,11; M=15,20,30,40; pmax=20,30;
quadrature 48..240; MC 5e4..8e5; EOM steps 500..8000) to results_pc012165_final.json.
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
G_STAR = 106.75


def fast_wg_summary(
    bm: dict, coll_dir: pathlib.Path, N: int = 7, M: int = 30,
    lon: bool = False, tmode: str = "asymptotic", mult: float = 1.0,
    include_W: bool = False, v_pts=None, find_deflag: bool = True,
    compute_lin: bool = False,
) -> dict:
    inp = xm.standard_sm_inputs(bm["mh2"], bm["lHS"], bm["lSS"])
    model = xm.XSMModel(
        include_gluon=False, include_W=include_W,
        thermal_mass_in_liouville=lon, thermal_mass_T=bm["Tn"],
        thermal_mass_mode=tmode, daisy_resum=bm["daisy_resum"],
    )
    model.updateModel(inp, T_n=bm["Tn"])
    sym_min = np.array([0.0, bm["w_s"]])
    brk_min = np.array([bm["v_h"], 0.0])
    mgr, solver = wd.setup_wallgo_manager(
        model, bm["Tn"], sym_min, brk_min, coll_dir,
        M=M, N=N, collision_multiplier=mult, include_off_eq=True,
        wall_thickness_guess=max(0.5, min(20.0, bm["L_w_Tn"])),
        max_iter=15, press_rel_tol=0.05,
    )
    out = {"v_J": float(solver.eom.hydrodynamics.vJ), "v_lte": float(mgr.wallSpeedLTE())}
    if find_deflag:
        ws = WallGo.WallSolverSettings(
            bIncludeOffEquilibrium=True, meanFreePathScale=50.0,
            wallThicknessGuess=max(0.5, min(20.0, bm["L_w_Tn"])),
        )
        r = mgr.solveWall(ws)
        out["deflag_vw"] = float(r.wallVelocity) if r.wallVelocity is not None else None
        out["deflag_err"] = float(r.wallVelocityError) if r.wallVelocityError is not None else None
        out["deflag_type"] = str(r.solutionType)
        out["deflag_success"] = bool(r.success)
        out["deflag_widths_Tn"] = [float(w * bm["Tn"]) for w in r.wallWidths] if getattr(r, "wallWidths", None) is not None else None
    if v_pts:
        curve = []
        wp = None
        for vw in v_pts:
            if abs(vw - out["v_J"]) < 0.02:
                continue
            try:
                rec, wp = wd.eval_pressure_point(solver, vw, wp, compute_lin_crit=compute_lin)
                curve.append(rec)
            except Exception as e:
                curve.append({"v_w": float(vw), "error": str(e)})
        out["curve"] = curve
    return out


def main():
    t0 = time.time()
    cache = json.loads((HERE / "benchmarks_cache.json").read_text())
    bms = {b["name"]: b for b in cache["bms"]}
    bm1_daisy = cache["bm1_daisy"]
    res = {"benchmarks": {}, "bm1_daisy": bm1_daisy}

    # 1. Full relativistic bridge + EOM + MC + convergence for ALL 6 benchmarks (~30s total!)
    print("=== 1. Relativistic Bridge + EOM + MC + Quadrature/ODE Convergence ===", flush=True)
    for name, bm in bms.items():
        dummy_wg = {"v_J": 0.7, "curve": []}
        rel = rpc.run_relativistic_bridge_and_eom(bm, dummy_wg)
        # Also evaluate dense P_net(gamma) zero diagnostics
        species, channels, _ = tr.build_xsm_spectrum_and_channels(bm["params"], bm["v_h"], bm["w_s"], bm["Tn"], True)
        gs = np.geomspace(1.01, 1e4, 80)
        z_lw, z_th = [], []
        prev_lw = prev_th = None
        for g in gs:
            gf = float(g)
            p11 = tr.P_1to1_ballistic_total(species, gf, bm["Tn"], None, n_p=120, n_mu=64)
            plw = tr.P_GJS_LL(channels, gf, bm["Tn"], L_w_wall=bm["L_w"], ir_mode="max_mth_msat", n_k=96, n_x=96)["P_tot"]
            pth = tr.P_GJS_LL(channels, gf, bm["Tn"], L_w_wall=None, ir_mode="max_mth_msat", n_k=96, n_x=96)["P_tot"]
            ylw = (bm["Delta_V_0"] - p11 - plw) / bm["Delta_V_0"]
            yth = (bm["Delta_V_0"] - p11 - pth) / bm["Delta_V_0"]
            if prev_lw is not None and prev_lw[1] * ylw <= 0.0:
                z_lw.append([prev_lw[0], gf, prev_lw[1], ylw])
            if prev_th is not None and prev_th[1] * yth <= 0.0:
                z_th.append([prev_th[0], gf, prev_th[1], yth])
            prev_lw = (gf, ylw)
            prev_th = (gf, yth)
        rel["zeros_Lw_brackets"] = z_lw
        rel["zeros_thin_brackets"] = z_th
        # Check EOM sensitivity to GJS_sat_Lw (note if multiple zeros exist!)
        res["benchmarks"][name] = {"meta": bm, "relativistic": rel}
        eom_lw = rel["eom_results"]["GJS_sat_Lw"]
        eom_th = rel["eom_results"]["GJS_sat_thin"]
        print(f"  {name:18s}: alpha={bm['alpha_n']:.4f} dV0/Pball={bm['dV0_over_P_ball']:.3f} "
              f"geq_Lw={eom_lw['gamma_eq']} (gcoll={eom_lw['beta_runs'][0]['gamma_coll']:.2f}) "
              f"geq_thin={eom_th['gamma_eq']} z_Lw={len(z_lw)} z_th={len(z_th)}", flush=True)

    # 2. WallGo friction curves (deflag + deton) on BM1_WallGo_Tn100, BM1_xSM_120_0.90, BM3, BM5 (~1.5 min!)
    print("\n=== 2. WallGo Friction Curves P_op(v_w) ===", flush=True)
    wg_curves = {}
    for name, vpts in [
        ("BM1_WallGo_Tn100", [0.20, 0.35, 0.50, 0.60, 0.75, 0.85, 0.92, 0.96, 0.98, 0.99]),
        ("BM1_xSM_120_0.90", [0.20, 0.35, 0.50, 0.60, 0.75, 0.85, 0.92, 0.96, 0.98, 0.99]),
        ("BM3_xSM_100_0.85", [0.25, 0.45, 0.60, 0.80, 0.92, 0.96, 0.98, 0.99]),
        ("BM5_xSM_100_0.88", [0.30, 0.50, 0.70, 0.85, 0.92, 0.96, 0.98, 0.99]),
    ]:
        bm = bms[name]
        # Use N=9 for BM1_WallGo_Tn100 (or N=7 for speed across all)
        cdir = COLL_ROOT / "qcd_asym_N7"
        wg_curves[name] = fast_wg_summary(bm, cdir, N=7, M=30, v_pts=vpts, find_deflag=True, compute_lin=True)
        print(f"  {name:18s}: v_J={wg_curves[name]['v_J']:.4f} v_lte={wg_curves[name]['v_lte']:.3f} deflag={wg_curves[name]['deflag_vw']} ({wg_curves[name]['deflag_type']}) n_pts={len(wg_curves[name]['curve'])}", flush=True)
    res["wallgo_curves_N7"] = wg_curves

    # 3. Direct Ballistic 1->1 Matching Check on BM5 (strong detonation) & BM1 (collisionMultiplier -> 0)!
    print("\n=== 3. Ballistic 1->1 Matching Check (collisionMultiplier -> 0) ===", flush=True)
    ball_check = {}
    for name in ["BM1_xSM_120_0.90", "BM5_xSM_100_0.88"]:
        bm = bms[name]
        sp, _, _ = tr.build_xsm_spectrum_and_channels(bm["params"], bm["v_h"], bm["w_s"], bm["Tn"], include_thermal_mass_in_1to1=False)
        p_t95 = tr.P_1to1_ballistic_species(sp[0], 1.0 / math.sqrt(1 - 0.95**2), bm["Tn"], None, n_p=160, n_mu=80)
        p_t99 = tr.P_1to1_ballistic_species(sp[0], 1.0 / math.sqrt(1 - 0.99**2), bm["Tn"], None, n_p=160, n_mu=80)
        rows = []
        for mult in [1.0, 0.3, 0.1, 0.03, 0.01]:
            w = fast_wg_summary(bm, COLL_ROOT / "qcd_asym_N7", N=7, M=30, mult=mult, v_pts=[0.95, 0.99], find_deflag=False)
            rows.append({"mult": mult, "pts": w["curve"]})
        # Also evaluate exact LTE P_eq(top) = p_eq,t(m_sym=0) - p_eq,t(m_brk)
        mt = math.sqrt(sp[0].msq_brk)
        u, wt = np.polynomial.legendre.leggauss(200); u = 10*(u+1); wt = 10*wt
        p_ = u * bm["Tn"]
        def peq_f(msq):
            E_ = np.sqrt(p_**2 + msq)
            return 12.0 * float(np.sum((p_**4 / E_) / (np.exp(np.clip(E_/bm["Tn"],0,500))+1) * wt * bm["Tn"])) / (6*math.pi**2)
        dp_eq_top = peq_f(0.0) - peq_f(mt**2)
        ball_check[name] = {
            "P_1to1_top_ball_v95": p_t95,
            "P_1to1_top_ball_v99": p_t99,
            "dp_eq_top_Tn": dp_eq_top,
            "expected_P_out_ball_v95": p_t95 - dp_eq_top,
            "expected_P_out_ball_v99": p_t99 - dp_eq_top,
            "rows": rows,
        }
        print(f"  {name}: exp P_out_ball(0.99)={p_t99-dp_eq_top:.3e}, mult=0.01 P_out={rows[-1]['pts'][-1].get('P_out')}", flush=True)
    res["ballistic_limit_check"] = ball_check

    # 4. QCD IR-screening & thermal-mass sweep on BM1_WallGo_Tn100 AND BM1_xSM_120_0.90
    print("\n=== 4. QCD IR-screening & Thermal-Mass Sweep ===", flush=True)
    ir_qcd = {}
    for name in ["BM1_WallGo_Tn100", "BM1_xSM_120_0.90"]:
        bm = bms[name]
        ir_qcd[name] = {}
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
            r = fast_wg_summary(bm, COLL_ROOT / cdir, N=7, M=30, lon=lon, tmode=tmode, mult=mult, v_pts=[0.40, 0.95], find_deflag=True)
            ir_qcd[name][lbl] = r
            print(f"  {name:16s} {lbl:15s}: vw={r['deflag_vw']} ({r['deflag_type']})", flush=True)
    res["ir_sweep_qcd"] = ir_qcd

    # 5. EW (TopL+TopR+W, N=5) thermal-mass ablation (2607.14867!) & IR-screening
    print("\n=== 5. EW (TopL+TopR+W, N=5) Thermal Mass & IR Screening ===", flush=True)
    ew_res = {}
    for name in ["BM1_WallGo_Tn100", "BM1_xSM_120_0.90"]:
        bm = bms[name]
        ew_res[name] = {}
        for lbl, cdir, lon, tmode in [
            ("ew_asym_Loff",   "ew_asym_N5",   False, "asymptotic"),
            ("ew_asym_Lon",    "ew_asym_N5",   True,  "asymptotic"),
            ("ew_debye_Lon",   "ew_debye_N5",  True,  "debye"),
            ("ew_irsoft_Loff", "ew_irsoft_N5", False, "asymptotic"),
            ("ew_irsoft_Lon",  "ew_irsoft_N5", True,  "asymptotic"),
        ]:
            r = fast_wg_summary(bm, COLL_ROOT / cdir, N=5, M=30, lon=lon, tmode=tmode, include_W=True, v_pts=[0.40, 0.95], find_deflag=True)
            ew_res[name][lbl] = r
            print(f"  {name:16s} {lbl:15s}: vw={r['deflag_vw']} ({r['deflag_type']})", flush=True)
    res["ew_thermal_ir"] = ew_res

    # 6. WallGo Convergence Suite: N=5,7,9,11; M=15,20,30,40; pmax=20,30!
    print("\n=== 6. WallGo Convergence (N, M, pmax) ===", flush=True)
    conv_N = {}
    for name in ["BM1_WallGo_Tn100", "BM1_xSM_120_0.90"]:
        bm = bms[name]
        conv_N[name] = {}
        for N in [5, 7, 9, 11]:
            cdir = COLL_ROOT / f"qcd_asym_N{N}"
            if cdir.exists():
                r = fast_wg_summary(bm, cdir, N=N, M=30, v_pts=[0.40, 0.95], find_deflag=True)
                conv_N[name][f"N{N}"] = r
                print(f"  {name:16s} N={N:2d} M=30: vw={r['deflag_vw']} err={r['deflag_err']}", flush=True)
    conv_M = {}
    for M in [15, 20, 30, 40]:
        r = fast_wg_summary(bms["BM1_WallGo_Tn100"], COLL_ROOT / "qcd_asym_N7", N=7, M=M, v_pts=[0.40, 0.95], find_deflag=True)
        conv_M[f"M{M}"] = r
        print(f"  BM1_WallGo_Tn100 N= 7 M={M:2d}: vw={r['deflag_vw']} err={r['deflag_err']}", flush=True)
    conv_pmax = {}
    for pm, cdir in [(20, "qcd_asym_N7"), (30, "qcd_asym_pmax30_N7")]:
        r = fast_wg_summary(bms["BM1_WallGo_Tn100"], COLL_ROOT / cdir, N=7, M=30, v_pts=[0.40, 0.95], find_deflag=True)
        conv_pmax[f"pmax{pm}"] = r
        print(f"  BM1_WallGo_Tn100 pmax={pm}: vw={r['deflag_vw']} err={r['deflag_err']}", flush=True)
    res["wallgo_convergence"] = {"N": conv_N, "M": conv_M, "pmax": conv_pmax}

    # 7. Matching-point sensitivity gamma_match in [2, 3, 5, 7, 10] on BM5_xSM_100_0.88!
    bm5 = bms["BM5_xSM_100_0.88"]
    wg5 = wg_curves["BM5_xSM_100_0.88"]["curve"]
    sp5, ch5, _ = tr.build_xsm_spectrum_and_channels(bm5["params"], bm5["v_h"], bm5["w_s"], bm5["Tn"], True)
    match_sens = []
    for pt in wg5:
        if pt.get("v_w", 0) > 0.80 and "pressure_wallgo" in pt:
            gw = pt["gamma_w"]
            p_wg = -pt["pressure_wallgo"]
            p11 = tr.P_1to1_ballistic_total(sp5, gw, bm5["Tn"], None, n_p=120, n_mu=64)
            ptr_lw = tr.P_GJS_LL(ch5, gw, bm5["Tn"], L_w_wall=bm5["L_w"], ir_mode="max_mth_msat")["P_tot"]
            ptr_th = tr.P_GJS_LL(ch5, gw, bm5["Tn"], L_w_wall=None, ir_mode="max_mth_msat")["P_tot"]
            match_sens.append({
                "v_w": pt["v_w"], "gamma_w": gw,
                "P_net_WallGo": p_wg, "P_net_ball_1to1": bm5["Delta_V_0"] - p11,
                "P_TR_GJS_Lw": ptr_lw, "P_TR_GJS_thin": ptr_th,
                "jump_over_rho": (p_wg - (bm5["Delta_V_0"] - p11)) / bm5["rho_rad"],
                "jump_over_dV0": (p_wg - (bm5["Delta_V_0"] - p11)) / bm5["Delta_V_0"],
                "P_TR_Lw_over_dV0": ptr_lw / bm5["Delta_V_0"],
                "P_TR_thin_over_dV0": ptr_th / bm5["Delta_V_0"],
            })
    res["matching_sensitivity_BM5"] = match_sens
    res["wall_time_s"] = time.time() - t0

    out_path = HERE / "results_pc012165_final.json"
    out_path.write_text(json.dumps(rpc.json_clean(res), indent=2))
    print(f"\nDONE in {time.time()-t0:.1f}s -> {out_path} ({out_path.stat().st_size/1024:.1f} KB)", flush=True)


if __name__ == "__main__":
    main()
