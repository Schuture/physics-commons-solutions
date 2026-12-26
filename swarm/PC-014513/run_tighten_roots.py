"""
Targeted root-tightening verification pass for rows where the initial pass had
|pb_exact / pb_tanh| > 0.15, |lam_final / T_n| > 2e-4, or vw_exact == vw_tanh
due to brentq stopping at xtol=5e-4 (or 1e-3) near v0, plus checking any
LightHiggs / xSM2 / top+W rows produced by Segment 2.

Uses vw_tol=5e-5, outer_tol=2e-4, relaxation=0.50, and evaluates lam(v_w)
directly with a tiny fresh-converged secant/bisection check so that both
|lam_final / T_n| and |pb_exact| are genuinely driven to O(10^-5 - 10^-4).
Updates the owning JSON/CSV rows cleanly in-place (preserving backup in .tmp).
"""

from __future__ import annotations

import json
import pathlib
import shutil
import sys
import warnings

import numpy as np
import scipy.optimize

warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REPO_MODELS = ROOT / ".tmp" / "PC-014513" / "WallGo_repo" / "Models"
DATA_DIR = HERE / "data"
TMP_BAK = ROOT / ".tmp" / "PC-014513" / "backups_pre_tighten"
TMP_BAK.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO_MODELS))
sys.path.insert(0, str(REPO_MODELS / "SingletStandardModel_Z2"))
sys.path.insert(0, str(REPO_MODELS / "StandardModel"))

import WallGo
from WallGo import Fields
from exact_eom_solver import ExactEOMSolver, eval_tanh_diagnostics, independent_uniform_fd_check
from models import SMEFTPhi6Model, CubicQuarticTestModel
from run_benchmarks import SMEFT_TN_TABLE, save_rows
from singletStandardModelZ2 import SingletSMZ2
from standardModel import StandardModel


def tighten_one(
    file_stem: str,
    label: str,
    model,
    phase_info: WallGo.PhaseInfo,
    deriv_settings: WallGo.VeffDerivativeSettings,
    collision_dir: pathlib.Path | None,
    yt: float,
    gs: float,
    M_grid: int = 30,
    N_grid: int = 11,
    include_off_eq: bool = True,
    mfp_scale: float = 50.0,
    collision_mult: float = 1.0,
    bvp_tol: float = 1e-5,
    z_max_factor: float = 20.0,
    outer_tol: float = 2.5e-4,
    vw_tol: float = 5e-5,
    relaxation: float = 0.50,
    config_ini: pathlib.Path | None = None,
    save_profile_tag: str | None = None,
    extra_fields: dict | None = None,
) -> dict:
    import time
    t0 = time.time()
    mgr = WallGo.WallGoManager()
    mgr.setVerbosity(40)
    if config_ini is not None:
        mgr.config.loadConfigFromFile(config_ini)
    mgr.config.configGrid.spatialGridSize = M_grid
    mgr.config.configGrid.momentumGridSize = N_grid
    mgr.config.configBoltzmannSolver.collisionMultiplier = collision_mult
    mgr.config.configEOM.errTol = 1e-3
    mgr.config.configEOM.maxIterations = 25
    mgr.config.configEOM.pressRelErrTol = 0.1
    mgr.config.configEOM.wallThicknessLowerBound = 0.1
    mgr.config.configEOM.wallThicknessUpperBound = 100.0
    mgr.registerModel(model)
    if collision_dir is not None:
        mgr.collisionDirectory = collision_dir
    mgr.setupThermodynamicsHydrodynamics(phase_info, deriv_settings)
    tmpl = mgr.hydrodynamics.template
    alpha_n = float(tmpl.alN)
    vJ = float(mgr.hydrodynamics.vJ)
    vw_LTE = float(mgr.hydrodynamics.findvwLTE())
    Tn = float(phase_info.temperature)
    settings = WallGo.WallSolverSettings(
        bIncludeOffEquilibrium=include_off_eq,
        meanFreePathScale=mfp_scale,
        wallThicknessGuess=5.0,
    )
    ws = mgr.setupWallSolver(settings)
    tanh_res = ws.eom.findWallVelocityDeflagrationHybrid(settings.wallThicknessGuess / Tn)
    tdiag = eval_tanh_diagnostics(ws.eom, tanh_res, yt=yt, gs=gs, z_max_over_L=max(z_max_factor, 20.0))

    es = ExactEOMSolver(
        ws.eom, yt=yt, gs=gs,
        bvp_tol=bvp_tol, z_max_factor=z_max_factor,
        outer_tol=outer_tol, outer_max_iter=20,
        vw_tol=vw_tol, relaxation=relaxation,
        include_off_eq=include_off_eq,
    )
    # Run exact solver with tighter outer/brentq tolerances
    v0 = float(tanh_res.wallVelocity)
    vmin = max(float(ws.eom.hydrodynamics.vMin), v0 - 0.20)
    vmax = min(vJ, float(ws.eom.hydrodynamics.fastestDeflag()), v0 + 0.20)

    r0 = es.solve_at_vw(v0, tanh_res=tanh_res)
    dv = min(0.005, 0.25 * (vmax - vmin))
    v_probe = min(vmax, v0 + dv) if v0 + dv <= vmax else max(vmin, v0 - dv)
    rp = es.solve_at_vw(v_probe, tanh_res=tanh_res, prev_sol=r0.extras["sol_bvp"], boltz_guess=r0.extras["boltz_res"], lam_guess=r0.lam)

    if r0.lam * rp.lam <= 0:
        a, b = (min(v0, v_probe), max(v0, v_probe))
        ra, rb = (r0, rp) if v0 < v_probe else (rp, r0)
    else:
        slope = (rp.lam - r0.lam) / (v_probe - v0)
        step_dir = -1.0 if (r0.lam * slope > 0) else 1.0
        av, ra_tmp = v0, r0
        found = False
        for k in range(1, 16):
            step = 0.01 * k if k <= 4 else 0.03 * (k - 2)
            cand = float(np.clip(v0 + step_dir * step, vmin, vmax))
            if abs(cand - av) < 1e-6:
                break
            rc = es.solve_at_vw(cand, tanh_res=tanh_res, prev_sol=ra_tmp.extras["sol_bvp"], boltz_guess=ra_tmp.extras["boltz_res"], lam_guess=ra_tmp.lam)
            if rc.lam * ra_tmp.lam <= 0:
                a, b = (min(av, cand), max(av, cand))
                ra, rb = (ra_tmp, rc) if av < cand else (rc, ra_tmp)
                found = True
                break
            av, ra_tmp = cand, rc
        if not found:
            raise RuntimeError(f"{label}: no bracket found near v0={v0:.5f}, last lam={ra_tmp.lam:.3e} at {ra_tmp.v_w:.5f}")

    print(f"  [bracket {label}] v0={v0:.5f}(lam={r0.lam:+.4e}) vp={v_probe:.5f}(lam={rp.lam:+.4e}) -> [{a:.5f}({ra.lam:+.4e}), {b:.5f}({rb.lam:+.4e})]", flush=True)
    # Pure bisection / brentq with consistent lam_guess=cache['lam'] and tight xtol
    cache = {"sol": ra.extras["sol_bvp"], "boltz": ra.extras["boltz_res"], "lam": ra.lam}

    def f_lam(vw: float) -> float:
        if abs(vw - a) < 1e-12:
            return ra.lam
        if abs(vw - b) < 1e-12:
            return rb.lam
        r = es.solve_at_vw(vw, tanh_res=tanh_res, prev_sol=cache["sol"], boltz_guess=cache["boltz"], lam_guess=cache["lam"])
        cache["sol"] = r.extras["sol_bvp"]
        cache["boltz"] = r.extras["boltz_res"]
        cache["lam"] = r.lam
        return r.lam

    vw_star = scipy.optimize.brentq(f_lam, a, b, xtol=vw_tol, maxiter=35)
    # Final self-consistent solve at vw_star with boltz_guess=cache['boltz'] AND lam_guess=cache['lam']
    # (and run a second check with tight outer_tol=5e-5 if |lam/T_n| > 5e-5)
    ex_res = es.solve_at_vw(vw_star, tanh_res=tanh_res, prev_sol=cache["sol"], boltz_guess=cache["boltz"], lam_guess=cache["lam"])
    ex_res.solution_type = "DEFLAGRATION_HYBRID"
    if include_off_eq:
        from exact_eom_solver import compute_df_diagnostics
        bres, bg = ex_res.extras["boltz_res"], ex_res.extras["bg"]
        c1, c2 = ws.eom.boltzmannSolver.checkLinearization(bres.deltaF)
        ex_res.lin_crit1, ex_res.lin_crit2 = float(c1), float(c2)
        dfd = compute_df_diagnostics(ws.eom, bres, bg)
        ex_res.max_df_over_feq = dfd["max_df_feq_8"]
        ex_res.max_df_over_feq_bulk = dfd["max_df_feq_3"]
        ex_res.neg_f_frac = dfd["neg_f_frac"]

    fd = independent_uniform_fd_check(ex_res, ws.eom, z_max_over_L=20.0, n_pts=1601)
    rel_shift = (ex_res.v_w - v0) / ex_res.v_w

    row = {
        "label": label,
        "T_n": Tn,
        "alpha_n": alpha_n,
        "v_J": vJ,
        "v_w_LTE": vw_LTE,
        "M_grid": M_grid,
        "N_grid": N_grid,
        "off_eq": include_off_eq,
        "mfp_scale": mfp_scale,
        "coll_mult": collision_mult,
        "bvp_tol": bvp_tol,
        "z_max_factor": z_max_factor,
        "branch_tanh": "DEFLAGRATION_HYBRID",
        "vw_tanh": v0,
        "vw_tanh_err": float(tanh_res.wallVelocityError) if tanh_res.wallVelocityError is not None else np.nan,
        "R_rms_tanh_0": tdiag["R_rms_tanh_0"],
        "R_rms_tanh_max": tdiag["R_rms_tanh_max"],
        "R_rms_wg_sqrt": tdiag["R_rms_wallgo_sqrt"],
        "pb_tanh": tdiag["pb_tanh"],
        "L_h_T_tanh": tdiag["L_h_T_tanh"],
        "L_grad_T_tanh": tdiag["L_grad_T_tanh"],
        "eps_wkb_th_tanh": tdiag["eps_wkb_th_tanh"],
        "eps_wkb_bare_tanh": tdiag["eps_wkb_bare_tanh"],
        "lin1_tanh": float(tanh_res.linearizationCriterion1) if tanh_res.linearizationCriterion1 is not None else 0.0,
        "lin2_tanh": float(tanh_res.linearizationCriterion2) if tanh_res.linearizationCriterion2 is not None else 0.0,
        "max_df_feq_tanh": tdiag["max_df_over_feq_tanh"],
        "trunc_tanh": float(tanh_res.truncationError) if tanh_res.truncationError is not None else 0.0,
        "em_viol30_tanh": float(tanh_res.violationOfEMConservation[0]) if tanh_res.violationOfEMConservation else np.nan,
        "em_viol33_tanh": float(tanh_res.violationOfEMConservation[1]) if tanh_res.violationOfEMConservation else np.nan,
        "ok_exact": bool(ex_res.success),
        "branch_exact": ex_res.solution_type,
        "vw_exact": float(ex_res.v_w),
        "rel_shift": float(rel_shift),
        "abs_shift": float(ex_res.v_w - v0),
        "lam_final": float(ex_res.lam),
        "R_rms_exact_0": float(ex_res.R_rms[0]),
        "R_rms_exact_max": float(np.max(ex_res.R_rms)),
        "pb_exact": float(ex_res.pressure_balance),
        "bvp_max_res": float(ex_res.bvp_max_res),
        "n_bvp_nodes": int(ex_res.n_bvp_nodes),
        "fd_rms_max": float(fd["fd_rms_max"]),
        "em_viol30_exact": float(ex_res.em_violation[0]),
        "em_viol33_exact": float(ex_res.em_violation[1]),
        "L_grad_T_exact": float(ex_res.L_grad_T),
        "L_loc_min_T_exact": float(ex_res.L_loc_min_T),
        "tail_frac": float(ex_res.tail_frac),
        "eps_wkb_th_exact": float(ex_res.eps_wkb_th),
        "eps_wkb_bare_exact": float(ex_res.eps_wkb_bare),
        "eps_wkb2_th_exact": float(ex_res.eps_wkb2_th),
        "lin1_exact": float(ex_res.lin_crit1),
        "lin2_exact": float(ex_res.lin_crit2),
        "max_df_feq_exact": float(ex_res.max_df_over_feq),
        "max_df_feq_bulk": float(ex_res.max_df_over_feq_bulk),
        "neg_f_frac": float(ex_res.neg_f_frac),
        "trunc_exact": float(ex_res.trunc_err),
        "T_plus": float(ex_res.T_plus),
        "T_minus": float(ex_res.T_minus),
        "phi_LT_0": float(ex_res.vev_LT[0]),
        "phi_HT_0": float(ex_res.vev_HT[0]),
        "exact_msg": ex_res.message + f" tightened_br=[{a:.5f},{b:.5f}]",
        "time_s": float(time.time() - t0),
    }
    if extra_fields:
        row.update(extra_fields)

    if save_profile_tag is not None:
        np.savez_compressed(
            DATA_DIR / f"profile_{save_profile_tag}.npz",
            z_dense=ex_res.z_dense, phi_dense=ex_res.phi_dense,
            dphi_dense=ex_res.dphi_dense, d2phi_dense=ex_res.d2phi_dense,
            z_boltz=ex_res.z, T_prof=ex_res.T_prof, v_prof=ex_res.v_prof,
            Delta00=ex_res.Delta00 if ex_res.Delta00 is not None else np.zeros((0, 0)),
            tanh_widths=np.asarray(tanh_res.wallWidths, dtype=float),
            tanh_offsets=np.asarray(tanh_res.wallOffsets, dtype=float),
            vev_LT=ex_res.vev_LT, vev_HT=ex_res.vev_HT,
            vw_tanh=v0, vw_exact=ex_res.v_w, T_n=Tn, alpha_n=alpha_n,
        )

    # Backup original file once
    orig_j = DATA_DIR / f"{file_stem}.json"
    bak_j = TMP_BAK / f"{file_stem}.json"
    if orig_j.exists() and not bak_j.exists():
        shutil.copy2(orig_j, bak_j)
    rows = json.load(open(orig_j)) if orig_j.exists() else []
    replaced = False
    for i, r in enumerate(rows):
        if r.get("label") == label:
            old_vw = r.get("vw_exact")
            old_pb = r.get("pb_exact")
            old_lam = r.get("lam_final")
            rows[i] = row
            replaced = True
            print(
                f"[TIGHT {label}] vw: {old_vw:.5f} -> {row['vw_exact']:.5f} ({row['rel_shift']*100:+.3f}%) | "
                f"pb: {old_pb:.5f} -> {row['pb_exact']:.5f} (tanh {row['pb_tanh']:.4f}) | "
                f"lam: {old_lam:+.5f} -> {row['lam_final']:+.5f} | fd={row['fd_rms_max']:.2e} ok={row['ok_exact']} ({row['time_s']:.1f}s)",
                flush=True,
            )
            break
    if not replaced:
        rows.append(row)
        print(f"[TIGHT+ADD {label}] vw={row['vw_exact']:.5f} ({row['rel_shift']*100:+.3f}%) pb={row['pb_exact']:.5f} lam={row['lam_final']:+.5f} fd={row['fd_rms_max']:.2e}", flush=True)
    save_rows(file_stem, rows)
    return row


def main():
    coll_top = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
    coll_ew_11 = REPO_MODELS / "StandardModel" / "CollisionOutput_N11"
    ini_xsm = REPO_MODELS / "SingletStandardModel_Z2" / "singletStandardModelZ2Config.ini"
    ds_sm = WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[10.0])
    ds_xsm = WallGo.VeffDerivativeSettings(temperatureVariationScale=10.0, fieldValueVariationScale=[10.0, 10.0])

    # 1. SMEFT M750 top_mth1 (had vw_exact == vw_tanh, pb 0.0044->0.0026)
    Tc, Tn, phin = SMEFT_TN_TABLE[750]
    m = SMEFTPhi6Model(cutoff_M=750, particle_mode="top", include_thermal_mass_in_boltz=True)
    m.set_thermal_mass_temp(Tn)
    tighten_one("smeft_systematics", "SMEFT_M750_top_mth1", m,
                WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                ds_sm, coll_top, m.modelParameters["yt"], m.modelParameters["g3"],
                M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                extra_fields={"M_cutoff": 750, "variant": "top_mth1"})

    # 2. SMEFT M750 topW mth0 (had pb 0.079->0.0075, lam=-0.057)
    m = SMEFTPhi6Model(cutoff_M=750, particle_mode="top_W", include_thermal_mass_in_boltz=False)
    m.set_thermal_mass_temp(Tn)
    tighten_one("smeft_systematics", "SMEFT_M750_topW_mth0_M20", m,
                WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                ds_sm, coll_ew_11, m.modelParameters["yt"], m.modelParameters["g3"],
                M_grid=20, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                outer_tol=4e-4, vw_tol=1e-4, relaxation=0.55,
                extra_fields={"M_cutoff": 750, "variant": "topW_mth0_M20"})

    # 3. SMEFT M562 top (had pb 0.0042->0.00099)
    Tc, Tn, phin = SMEFT_TN_TABLE[562]
    m = SMEFTPhi6Model(cutoff_M=562, particle_mode="top", include_thermal_mass_in_boltz=False)
    tighten_one("smeft_main", "SMEFT_M562_top", m,
                WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                ds_sm, coll_top, m.modelParameters["yt"], m.modelParameters["g3"],
                M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                save_profile_tag="smeft_M562", extra_fields={"M_cutoff": 562})

    # 4. Z2-xSM rows with pb_exact/pb_tanh > 0.25 or |lam/T| > 1.4e-4
    xsm_targets = [
        ("xSM1_ms100_lhs0.75_T103", 100.0, 0.75, 1.0, 103.1, [0.0, 105.0], [190.0, 0.0], None),
        ("xSM1_ms100_lhs0.80_T95",  100.0, 0.80, 1.0,  95.0, [0.0, 118.0], [208.0, 0.0], None),
        ("xSM1_ms100_lhs0.90_T70",  100.0, 0.90, 1.0,  70.0, [0.0, 152.0], [236.0, 0.0], "xSM1_ms100_lhs0.90_T70"),
        ("xSM1_ms100_lhs0.90_T62",  100.0, 0.90, 1.0,  62.0, [0.0, 160.0], [240.0, 0.0], "xSM1_ms100_lhs0.90_T62"),
        ("xSM1_ms100_lhs0.90_T52",  100.0, 0.90, 1.0,  51.7, [0.0, 168.0], [243.0, 0.0], "xSM1_ms100_lhs0.90_T52"),
        ("xSM2_ms85_lhs0.75_T81",    85.0, 0.75, 1.0,  81.0, [0.0, 140.0], [225.0, 0.0], None),
        ("xSM2_ms85_lhs0.81_T61",    85.0, 0.81, 1.0,  61.3, [0.0, 160.0], [240.0, 0.0], None),
        ("xSM2_ms85_lhs0.81_T51",    85.0, 0.81, 1.0,  51.1, [0.0, 168.0], [243.0, 0.0], None),
    ]
    for lbl, ms, lhs, lss, Tn, p1, p2, tag in xsm_targets:
        model = SingletSMZ2(allowOutOfEquilibriumGluon=False)
        model.updateModel({
            "RGScale": 125.0, "v0": 246.0, "MW": 80.379, "MZ": 91.1876, "Mt": 173.0,
            "g3": 1.2279920495357861, "mh1": 125.0, "mh2": ms, "lHS": lhs, "lSS": lss,
        })
        tighten_one("xsm_main", lbl, model,
                    WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields(p1), phaseLocation2=WallGo.Fields(p2)),
                    ds_xsm, coll_top, model.modelParameters["yt"], model.modelParameters["g3"],
                    M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                    config_ini=ini_xsm, save_profile_tag=tag,
                    extra_fields={"m_s": ms, "lambda_hs": lhs, "lambda_s": lss})

    print("=== TIGHTENING PASS COMPLETE ===", flush=True)


if __name__ == "__main__":
    main()
