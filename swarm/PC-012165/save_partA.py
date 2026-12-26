import json, math, pathlib, sys, time
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import WallGo, xsm_model as xm, wallgo_driver as wd, transition_radiation as tr, bubble_eom as beom, run_pc012165 as rpc
COLL_ROOT = pathlib.Path(".tmp/collisions")

def fast_curve(bm, cdir, vpts, N=7, M=30):
    inp = xm.standard_sm_inputs(bm["mh2"], bm["lHS"], bm["lSS"])
    model = xm.XSMModel(include_gluon=False, include_W=False, thermal_mass_in_liouville=False,
                        thermal_mass_T=bm["Tn"], thermal_mass_mode="asymptotic", daisy_resum=bm["daisy_resum"])
    model.updateModel(inp, T_n=bm["Tn"])
    mgr, solver = wd.setup_wallgo_manager(
        model, bm["Tn"], np.array([0.0, bm["w_s"]]), np.array([bm["v_h"], 0.0]), cdir,
        M=M, N=N, collision_multiplier=1.0, include_off_eq=True,
        wall_thickness_guess=max(0.5, min(20.0, bm["L_w_Tn"])), max_iter=15, press_rel_tol=0.05)
    v_J = float(solver.eom.hydrodynamics.vJ)
    pts, wp = [], None
    for vw in vpts:
        if abs(vw - v_J) < 0.02: continue
        try:
            rec, wp = wd.eval_pressure_point(solver, vw, wp, compute_lin_crit=True)
            pts.append(rec)
        except Exception as e:
            pts.append({"v_w": float(vw), "error": str(e)})
    return {"v_J": v_J, "v_lte": float(mgr.wallSpeedLTE()), "curve": pts}

t0 = time.time()
cache = json.loads((HERE / "benchmarks_cache.json").read_text())
bms = {b["name"]: b for b in cache["bms"]}
res = {"benchmarks": {}, "bm1_daisy": cache["bm1_daisy"]}
for name, bm in bms.items():
    rel = rpc.run_relativistic_bridge_and_eom(bm, {"v_J": 0.7, "curve": []})
    sp, ch, _ = tr.build_xsm_spectrum_and_channels(bm["params"], bm["v_h"], bm["w_s"], bm["Tn"], True)
    gs = np.geomspace(1.01, 1e4, 80)
    z_lw, z_th = [], []
    plw0 = pth0 = None
    for g in gs:
        gf = float(g)
        p11 = tr.P_1to1_ballistic_total(sp, gf, bm["Tn"], None, n_p=100, n_mu=48)
        plw = tr.P_GJS_LL(ch, gf, bm["Tn"], L_w_wall=bm["L_w"], ir_mode="max_mth_msat", n_k=72, n_x=72)["P_tot"]
        pth = tr.P_GJS_LL(ch, gf, bm["Tn"], L_w_wall=None, ir_mode="max_mth_msat", n_k=72, n_x=72)["P_tot"]
        ylw = (bm["Delta_V_0"] - p11 - plw) / bm["Delta_V_0"]
        yth = (bm["Delta_V_0"] - p11 - pth) / bm["Delta_V_0"]
        if plw0 is not None and plw0[1] * ylw <= 0.0: z_lw.append([plw0[0], gf, plw0[1], ylw])
        if pth0 is not None and pth0[1] * yth <= 0.0: z_th.append([pth0[0], gf, pth0[1], yth])
        plw0 = (gf, ylw); pth0 = (gf, yth)
    rel["zeros_Lw_brackets"] = z_lw
    rel["zeros_thin_brackets"] = z_th
    rel["species_1to1_breakdown_1e4"] = [
        {"name": s.name, "P_1to1_1e4": (v := tr.P_1to1_ballistic_species(s, 1e4, bm["Tn"], None, 100, 48)), "over_dV0": v / bm["Delta_V_0"]}
        for s in sp
    ]
    res["benchmarks"][name] = {"meta": bm, "relativistic": rel}
    print(f"[A] {name}: geq_Lw={rel['eom_results']['GJS_sat_Lw']['gamma_eq']} z_Lw={len(z_lw)}", flush=True)

bm1t, bm5 = bms["BM1_WallGo_Tn100"], bms["BM5_xSM_100_0.88"]
c1 = fast_curve(bm1t, COLL_ROOT / "qcd_asym_N7", [0.20, 0.35, 0.45, 0.55, 0.75, 0.90, 0.96, 0.99])
c5 = fast_curve(bm5, COLL_ROOT / "qcd_asym_N7", [0.30, 0.50, 0.70, 0.85, 0.92, 0.96, 0.99])
res["wallgo_curves"] = {"BM1_WallGo_Tn100": c1, "BM5_xSM_100_0.88": c5}

sp5, ch5, _ = tr.build_xsm_spectrum_and_channels(bm5["params"], bm5["v_h"], bm5["w_s"], bm5["Tn"], True)
ms5 = []
for pt in c5["curve"]:
    if pt.get("v_w", 0) > c5["v_J"] and "pressure_wallgo" in pt:
        gw = pt["gamma_w"]
        p_wg = -pt["pressure_wallgo"]
        p11 = tr.P_1to1_ballistic_total(sp5, gw, bm5["Tn"], None, 100, 48)
        p_lw = tr.P_GJS_LL(ch5, gw, bm5["Tn"], L_w_wall=bm5["L_w"], ir_mode="max_mth_msat")["P_tot"]
        p_th = tr.P_GJS_LL(ch5, gw, bm5["Tn"], L_w_wall=None, ir_mode="max_mth_msat")["P_tot"]
        ms5.append({"v_w": pt["v_w"], "gamma_w": gw, "P_eq_wg": pt["P_eq"], "P_out_wg": pt["P_out"],
                    "P_net_wg": p_wg, "P_net_ball_all": bm5["Delta_V_0"] - p11, "P_TR_Lw": p_lw, "P_TR_thin": p_th,
                    "diff_over_dV0": (p_wg - (bm5["Delta_V_0"] - p11)) / bm5["Delta_V_0"]})
res["matching_BM5"] = ms5
res["wall_time_s"] = time.time() - t0
(HERE / "results_partA.json").write_text(json.dumps(rpc.json_clean(res), indent=2))
print(f"[A] DONE in {time.time()-t0:.1f}s", flush=True)
