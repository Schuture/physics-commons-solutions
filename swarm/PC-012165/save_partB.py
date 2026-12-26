import json, pathlib, sys, time
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import WallGo, xsm_model as xm, wallgo_driver as wd, run_pc012165 as rpc
COLL_ROOT = pathlib.Path(".tmp/collisions")

def fast_deflag(bm, cdir, N=7, M=30, lon=False, tmode="asymptotic", mult=1.0, include_W=False):
    inp = xm.standard_sm_inputs(bm["mh2"], bm["lHS"], bm["lSS"])
    model = xm.XSMModel(include_gluon=False, include_W=include_W, thermal_mass_in_liouville=lon,
                        thermal_mass_T=bm["Tn"], thermal_mass_mode=tmode, daisy_resum=bm["daisy_resum"])
    model.updateModel(inp, T_n=bm["Tn"])
    mgr, solver = wd.setup_wallgo_manager(
        model, bm["Tn"], np.array([0.0, bm["w_s"]]), np.array([bm["v_h"], 0.0]), cdir,
        M=M, N=N, collision_multiplier=mult, include_off_eq=True,
        wall_thickness_guess=4.0, max_iter=15, press_rel_tol=0.05)
    ws = WallGo.WallSolverSettings(bIncludeOffEquilibrium=True, meanFreePathScale=50.0, wallThicknessGuess=4.0)
    r = mgr.solveWall(ws)
    return {
        "v_J": float(solver.eom.hydrodynamics.vJ), "v_lte": float(mgr.wallSpeedLTE()),
        "deflag_vw": float(r.wallVelocity) if r.wallVelocity is not None else None,
        "deflag_err": float(r.wallVelocityError) if r.wallVelocityError is not None else None,
        "deflag_type": str(r.solutionType), "deflag_success": bool(r.success),
        "deflag_widths_Tn": [float(w * bm["Tn"]) for w in r.wallWidths] if getattr(r, "wallWidths", None) is not None else None,
    }

t0 = time.time()
cache = json.loads((HERE / "benchmarks_cache.json").read_text())
bm1t = {b["name"]: b for b in cache["bms"]}["BM1_WallGo_Tn100"]
res = {}

ir = {}
for lbl, cdir, lon, tmode, mult in [
    ("ir_mag_Loff",    "qcd_irmag_N7",     False, "asymptotic", 1.0),
    ("ir_soft_Loff",   "qcd_irsoft_N7",    False, "asymptotic", 1.0),
    ("branchina_Loff", "qcd_branchina_N7", False, "branchina",  1.0),
    ("branchina_Lon",  "qcd_branchina_N7", True,  "branchina",  1.0),
    ("asym_Loff",      "qcd_asym_N7",      False, "asymptotic", 1.0),
    ("asym_Lon",       "qcd_asym_N7",      True,  "asymptotic", 1.0),
    ("debye_Loff",     "qcd_debye_N7",     False, "debye",      1.0),
    ("debye_Lon",      "qcd_debye_N7",     True,  "debye",      1.0),
    ("ir_hard_Loff",   "qcd_irhard_N7",    False, "asymptotic", 1.0),
    ("mult_0.316",     "qcd_asym_N7",      False, "asymptotic", 0.316227766),
    ("mult_3.16",      "qcd_asym_N7",      False, "asymptotic", 3.16227766),
]:
    ir[lbl] = fast_deflag(bm1t, COLL_ROOT / cdir, N=7, M=30, lon=lon, tmode=tmode, mult=mult)
    print(f"[B-IR] {lbl:15s}: vw={ir[lbl]['deflag_vw']} err={ir[lbl]['deflag_err']}", flush=True)
res["ir_sweep_qcd_BM1_Tn100"] = ir

ew = {}
for lbl, cdir, lon, tmode in [
    ("ew_asym_Loff",   "ew_asym_N5",   False, "asymptotic"),
    ("ew_asym_Lon",    "ew_asym_N5",   True,  "asymptotic"),
    ("ew_debye_Lon",   "ew_debye_N5",  True,  "debye"),
    ("ew_irsoft_Loff", "ew_irsoft_N5", False, "asymptotic"),
    ("ew_irsoft_Lon",  "ew_irsoft_N5", True,  "asymptotic"),
]:
    ew[lbl] = fast_deflag(bm1t, COLL_ROOT / cdir, N=5, M=30, lon=lon, tmode=tmode, include_W=True)
    print(f"[B-EW] {lbl:15s}: vw={ew[lbl]['deflag_vw']} err={ew[lbl]['deflag_err']}", flush=True)
res["ew_thermal_ir_BM1_Tn100"] = ew

conv_N = {f"N{N}": fast_deflag(bm1t, COLL_ROOT / f"qcd_asym_N{N}", N=N, M=30) for N in [5, 7, 9, 11]}
conv_M = {f"M{M}": fast_deflag(bm1t, COLL_ROOT / "qcd_asym_N7", N=7, M=M) for M in [15, 20, 30, 40]}
conv_pm = {f"pmax{pm}": fast_deflag(bm1t, COLL_ROOT / cd, N=7, M=30) for pm, cd in [(20, "qcd_asym_N7"), (30, "qcd_asym_pmax30_N7")]}
res["wallgo_convergence_BM1_Tn100"] = {"N": conv_N, "M": conv_M, "pmax": conv_pm}
for k, v in conv_N.items(): print(f"[B-CN] {k}: {v['deflag_vw']} err={v['deflag_err']}", flush=True)
for k, v in conv_M.items(): print(f"[B-CM] {k}: {v['deflag_vw']} err={v['deflag_err']}", flush=True)
for k, v in conv_pm.items(): print(f"[B-CP] {k}: {v['deflag_vw']} err={v['deflag_err']}", flush=True)

res["wall_time_s"] = time.time() - t0
(HERE / "results_partB.json").write_text(json.dumps(rpc.json_clean(res), indent=2))
print(f"[B] DONE in {time.time()-t0:.1f}s", flush=True)
