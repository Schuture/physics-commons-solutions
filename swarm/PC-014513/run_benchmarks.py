"""
Systematic benchmark & convergence runner for PC-014513:
  Terminal wall speed of strong thermal electroweak bubbles (exact scalar-wall
  BVP vs single-scale tanh ansatz coupled to WallGo spectral Boltzmann + hydro).

Usage (with OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1):
  .tmp/PC-014513/venv/bin/python submission/PC-014513/run_benchmarks.py --suite limits
  .tmp/PC-014513/venv/bin/python submission/PC-014513/run_benchmarks.py --suite smeft
  .tmp/PC-014513/venv/bin/python submission/PC-014513/run_benchmarks.py --suite smeft_sys
  .tmp/PC-014513/venv/bin/python submission/PC-014513/run_benchmarks.py --suite xsm
  .tmp/PC-014513/venv/bin/python submission/PC-014513/run_benchmarks.py --suite lighthiggs
  .tmp/PC-014513/venv/bin/python submission/PC-014513/run_benchmarks.py --suite convergence
"""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import sys
import time
import warnings

import numpy as np

warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REPO_MODELS = ROOT / ".tmp" / "PC-014513" / "WallGo_repo" / "Models"
DATA_DIR = HERE / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO_MODELS))
sys.path.insert(0, str(REPO_MODELS / "SingletStandardModel_Z2"))
sys.path.insert(0, str(REPO_MODELS / "StandardModel"))

import WallGo
from WallGo.results import ESolutionType
from exact_eom_solver import (
    ExactEOMSolver,
    eval_tanh_diagnostics,
    independent_uniform_fd_check,
)
from models import CubicQuarticTestModel, SMEFTPhi6Model, find_Tc_and_Tn_1d
from singletStandardModelZ2 import SingletSMZ2
from standardModel import StandardModel


# Precomputed S_3(T_n)/T_n = 140 solutions from models.find_Tc_and_Tn_1d
# (reproducible with --recompute-tn).
SMEFT_TN_TABLE = {
    850: (125.98, 125.35, 139.04),
    800: (121.49, 120.22, 161.61),
    750: (116.33, 113.92, 182.67),
    700: (110.32, 105.99, 201.84),
    650: (103.11, 95.42, 218.74),
    625: (98.86, 88.46, 226.38),
    600: (94.02, 79.53, 233.48),
    575: (88.37, 66.68, 240.04),
    570: (87.11, 63.16, 241.29),
    568: (86.60, 61.59, 241.78),
    565: (85.81, 59.01, 242.51),
    562: (85.00, 56.07, 243.24),
    560: (84.45, 53.82, 243.72),
    558: (83.89, 51.25, 244.20),
}


def save_rows(name: str, rows: list[dict]) -> None:
    if not rows:
        return
    json_path = DATA_DIR / f"{name}.json"
    with open(json_path, "w") as f:
        json.dump(rows, f, indent=2)
    csv_path = DATA_DIR / f"{name}.csv"
    keys = list(dict.fromkeys(k for r in rows for k in r.keys()))
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys, restval="")
        w.writeheader()
        w.writerows(rows)
    print(f"[saved] {csv_path} ({len(rows)} rows)", flush=True)


def run_pair(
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
    outer_tol: float = 1e-3,
    vw_tol: float = 5e-4,
    relaxation: float = 0.65,
    try_detonation: bool = True,
    save_profile_tag: str | None = None,
    config_ini: pathlib.Path | None = None,
    run_fd_check: bool = True,
) -> dict:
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
    }

    settings = WallGo.WallSolverSettings(
        bIncludeOffEquilibrium=include_off_eq,
        meanFreePathScale=mfp_scale,
        wallThicknessGuess=5.0,
    )
    ws = mgr.setupWallSolver(settings)

    # First try deflagration/hybrid
    tanh_res = ws.eom.findWallVelocityDeflagrationHybrid(settings.wallThicknessGuess / Tn)
    branch = "DEFLAGRATION_HYBRID"
    if (tanh_res.wallVelocity is None or tanh_res.solutionType == ESolutionType.RUNAWAY) and try_detonation:
        det_list = ws.eom.findWallVelocityDetonation(
            vmin=min(vJ + 0.005, 0.98),
            vmax=0.99,
            wallThicknessIni=settings.wallThicknessGuess / Tn,
            nbrPointsMin=6,
            nbrPointsMax=16,
            rtol=0.02,
            onlySmallest=True,
        )
        det = det_list[0]
        if det.wallVelocity is not None and det.solutionType == ESolutionType.DETONATION:
            tanh_res = det
            branch = "DETONATION"
        else:
            branch = str(det.solutionType.name)

    row["branch_tanh"] = branch
    if tanh_res.wallVelocity is None:
        row.update({"vw_tanh": np.nan, "vw_exact": np.nan, "rel_shift": np.nan, "ok_exact": False, "time_s": time.time() - t0})
        print(f"[{label}] alN={alpha_n:.5f} vJ={vJ:.4f} vwLTE={vw_LTE:.4f} -> {branch} (no steady tanh root, {row['time_s']:.1f}s)", flush=True)
        return row

    tdiag = eval_tanh_diagnostics(ws.eom, tanh_res, yt=yt, gs=gs, z_max_over_L=max(z_max_factor, 20.0))
    row.update({
        "vw_tanh": float(tanh_res.wallVelocity),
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
    })

    es = ExactEOMSolver(
        ws.eom, yt=yt, gs=gs,
        bvp_tol=bvp_tol, z_max_factor=z_max_factor,
        outer_tol=outer_tol, outer_max_iter=25,
        vw_tol=vw_tol, relaxation=relaxation,
        include_off_eq=include_off_eq,
    )
    ex_res = es.find_wall_velocity(tanh_res)
    rel_shift = (ex_res.v_w - tanh_res.wallVelocity) / ex_res.v_w if ex_res.v_w else np.nan

    fd = independent_uniform_fd_check(ex_res, ws.eom, z_max_over_L=20.0, n_pts=1601) if run_fd_check else {"fd_rms_max": np.nan}

    row.update({
        "ok_exact": bool(ex_res.success),
        "branch_exact": ex_res.solution_type,
        "vw_exact": float(ex_res.v_w),
        "rel_shift": float(rel_shift),
        "abs_shift": float(ex_res.v_w - tanh_res.wallVelocity),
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
        "exact_msg": ex_res.message,
        "time_s": float(time.time() - t0),
    })

    if save_profile_tag is not None:
        np.savez_compressed(
            DATA_DIR / f"profile_{save_profile_tag}.npz",
            z_dense=ex_res.z_dense,
            phi_dense=ex_res.phi_dense,
            dphi_dense=ex_res.dphi_dense,
            d2phi_dense=ex_res.d2phi_dense,
            z_boltz=ex_res.z,
            T_prof=ex_res.T_prof,
            v_prof=ex_res.v_prof,
            Delta00=ex_res.Delta00 if ex_res.Delta00 is not None else np.array([]),
            tanh_widths=np.asarray(tanh_res.wallWidths),
            tanh_offsets=np.asarray(tanh_res.wallOffsets),
            vev_LT=ex_res.vev_LT,
            vev_HT=ex_res.vev_HT,
            vw_tanh=float(tanh_res.wallVelocity),
            vw_exact=float(ex_res.v_w),
            T_n=Tn,
            alpha_n=alpha_n,
        )

    print(
        f"[{label}] alN={alpha_n:.5f} {branch} vw: tanh={row['vw_tanh']:.5f} exact={row['vw_exact']:.5f} "
        f"({rel_shift:+.3%}) | R_rms: {row['R_rms_tanh_max']:.3f}->{row['R_rms_exact_max']:.2e} (fd {row['fd_rms_max']:.2e}) | "
        f"LT: {row['L_h_T_tanh']:.2f}->{row['L_grad_T_exact']:.2f} (loc {row['L_loc_min_T_exact']:.2f}) "
        f"epsWKB={row['eps_wkb_th_exact']:.3f} tail={row['tail_frac']:.3f} ok={row['ok_exact']} ({row['time_s']:.1f}s)",
        flush=True,
    )
    return row


def suite_limits():
    print("\n================ SUITE: LIMITS (Cubic+Quartic LTE) ================", flush=True)
    rows = []
    cq = CubicQuarticTestModel(D=0.16, E=0.05, lam=0.12, T0=100.0)
    Tc, phic, Lc = cq.Tc_and_phic()
    for frac in [0.995, 0.99, 0.97, 0.94, 0.90]:
        Tn = frac * Tc
        r = run_pair(
            label=f"CQ_Tn{frac:.3f}Tc",
            model=cq,
            phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phic])),
            deriv_settings=WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[5.0]),
            collision_dir=None, yt=1.0, gs=1.2, M_grid=40, N_grid=11,
            include_off_eq=False, mfp_scale=20.0, bvp_tol=1e-6, outer_tol=1e-5, vw_tol=1e-4,
            try_detonation=False,
        )
        r["Tn_over_Tc"] = frac
        r["Lc_Tc"] = Lc * Tc
        rows.append(r)
    save_rows("limits_cubic_quartic", rows)


def suite_smeft(recompute_tn: bool = False):
    print("\n================ SUITE: SMEFT phi^6 MAIN SCAN (top-only, m_th=0) ================", flush=True)
    rows = []
    coll_dir = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
    cutoffs = [850, 750, 700, 650, 625, 600, 575, 570, 565, 562, 560, 558]
    for M in cutoffs:
        m = SMEFTPhi6Model(cutoff_M=M, particle_mode="top", include_thermal_mass_in_boltz=False)
        veff = m.getEffectivePotential()
        ds = WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[10.0])
        veff.configureDerivatives(ds)
        if recompute_tn or M not in SMEFT_TN_TABLE:
            Tc, Tn, phin = find_Tc_and_Tn_1d(veff, T_low=10.0, T_high=180.0, S_target=140.0)
        else:
            Tc, Tn, phin = SMEFT_TN_TABLE[M]
        tag = f"smeft_M{M}" if M in (750, 625, 600, 575, 560) else None
        try:
            r = run_pair(
                label=f"SMEFT_M{M}_top",
                model=m,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                deriv_settings=ds,
                collision_dir=coll_dir,
                yt=m.modelParameters["yt"],
                gs=m.modelParameters["g3"],
                M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4,
                relaxation=0.65, try_detonation=True, save_profile_tag=tag,
            )
        except Exception as e:
            r = {"label": f"SMEFT_M{M}_top", "M_cutoff": M, "T_c": Tc, "T_n": Tn, "error": str(e)}
            print(f"[SMEFT_M{M}_top] ERR: {e}", flush=True)
        r["M_cutoff"] = M
        r["T_c"] = Tc
        rows.append(r)
        save_rows("smeft_main", rows)


def suite_smeft_sys():
    print("\n================ SUITE: SMEFT phi^6 SYSTEMATICS (top+W, m_th, coll_mult, daisy, LTE) ================", flush=True)
    rows = []
    coll_top = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
    coll_ew = REPO_MODELS / "StandardModel" / "CollisionOutput_N11"
    ds = WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[10.0])

    for M in [750, 650, 600, 575, 560]:
        Tc, Tn, phin = SMEFT_TN_TABLE[M]
        # 1. top + W, m_th = 0
        for mth in [False, True]:
            m = SMEFTPhi6Model(cutoff_M=M, particle_mode="top_W", include_thermal_mass_in_boltz=mth)
            m.set_thermal_mass_temp(Tn)
            try:
                r = run_pair(
                    label=f"SMEFT_M{M}_topW_mth{int(mth)}",
                    model=m,
                    phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                    deriv_settings=ds, collision_dir=coll_ew,
                    yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                    M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                    bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4, relaxation=0.6,
                )
            except Exception as e:
                r = {"label": f"SMEFT_M{M}_topW_mth{int(mth)}", "error": str(e)}
                print(f"[SMEFT_M{M}_topW_mth{int(mth)}] ERR: {e}", flush=True)
            r["M_cutoff"] = M; r["variant"] = f"topW_mth{int(mth)}"
            rows.append(r)

        # 2. top-only with thermal mass
        m_th = SMEFTPhi6Model(cutoff_M=M, particle_mode="top", include_thermal_mass_in_boltz=True)
        m_th.set_thermal_mass_temp(Tn)
        try:
            r = run_pair(
                label=f"SMEFT_M{M}_top_mth1",
                model=m_th,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                deriv_settings=ds, collision_dir=coll_top,
                yt=m_th.modelParameters["yt"], gs=m_th.modelParameters["g3"],
                M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4, relaxation=0.6,
            )
        except Exception as e:
            r = {"label": f"SMEFT_M{M}_top_mth1", "error": str(e)}
            print(f"[SMEFT_M{M}_top_mth1] ERR: {e}", flush=True)
        r["M_cutoff"] = M; r["variant"] = "top_mth1"
        rows.append(r)

        # 3. collision multiplier 0.5 and 2.0 (top-only, matched mfp)
        for cm in [0.5, 2.0]:
            m = SMEFTPhi6Model(cutoff_M=M, particle_mode="top", include_thermal_mass_in_boltz=False)
            try:
                r = run_pair(
                    label=f"SMEFT_M{M}_top_cm{cm}",
                    model=m,
                    phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                    deriv_settings=ds, collision_dir=coll_top,
                    yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                    M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0 / cm, collision_mult=cm,
                    bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4, relaxation=0.6,
                )
            except Exception as e:
                r = {"label": f"SMEFT_M{M}_top_cm{cm}", "error": str(e)}
                print(f"[SMEFT_M{M}_top_cm{cm}] ERR: {e}", flush=True)
            r["M_cutoff"] = M; r["variant"] = f"top_cm{cm}"
            rows.append(r)
        save_rows("smeft_systematics", rows)


def suite_xsm():
    print("\n================ SUITE: Z2-xSM BENCHMARKS (2510.27691v2 & 2612.31337v1) ================", flush=True)
    rows = []
    coll_dir = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
    ini = REPO_MODELS / "SingletStandardModel_Z2" / "singletStandardModelZ2Config.ini"
    ds = WallGo.VeffDerivativeSettings(temperatureVariationScale=10.0, fieldValueVariationScale=[10.0, 10.0])

    # Benchmarks: (label, ms, lhs, lss, Tn, phase1_guess, phase2_guess, v0, mW, mZ, Mt, mh1)
    # Verified metastable Z2-xSM (SingletSMZ2, exact 2510.27691v2 potential) benchmarks
    # spanning alpha_n from 0.0080 to 0.1179 across WGdef, BM:xSM1, and BM:xSM2.
    # (T values lie inside the metastable window T_0 < T < T_c where both (0,w) and (v,0) exist.)
    bms = [
        ("xSM_WGdef_ms120_lhs0.90_T100", 120.0, 0.90, 1.0, 100.0, [0.0, 105.0], [195.0, 0.0], 246.0, 80.379, 91.1876, 173.0, 125.0),
        ("xSM_WGdef_ms120_lhs0.90_T95",  120.0, 0.90, 1.0,  95.2, [0.0, 115.0], [208.0, 0.0], 246.0, 80.379, 91.1876, 173.0, 125.0),
        ("xSM_WGdef_ms120_lhs0.90_T84",  120.0, 0.90, 1.0,  84.4, [0.0, 130.0], [222.0, 0.0], 246.0, 80.379, 91.1876, 173.0, 125.0),
        ("xSM1_ms100_lhs0.75_T103",      100.0, 0.75, 1.0, 103.1, [0.0, 105.0], [190.0, 0.0], 246.0, 80.379, 91.1876, 173.0, 125.0),
        ("xSM1_ms100_lhs0.80_T95",       100.0, 0.80, 1.0,  95.1, [0.0, 115.0], [208.0, 0.0], 246.0, 80.379, 91.1876, 173.0, 125.0),
        ("xSM1_ms100_lhs0.80_T88",       100.0, 0.80, 1.0,  88.1, [0.0, 125.0], [218.0, 0.0], 246.0, 80.379, 91.1876, 173.0, 125.0),
        ("xSM1_ms100_lhs0.90_T75",       100.0, 0.90, 1.0,  75.5, [0.0, 145.0], [232.0, 0.0], 246.0, 80.379, 91.1876, 173.0, 125.0),
        ("xSM1_ms100_lhs0.90_T70",       100.0, 0.90, 1.0,  70.0, [0.0, 152.0], [236.0, 0.0], 246.0, 80.379, 91.1876, 173.0, 125.0),
        ("xSM1_ms100_lhs0.90_T62",       100.0, 0.90, 1.0,  62.0, [0.0, 160.0], [240.0, 0.0], 246.0, 80.379, 91.1876, 173.0, 125.0),
        ("xSM1_ms100_lhs0.90_T52",       100.0, 0.90, 1.0,  51.7, [0.0, 168.0], [243.0, 0.0], 246.0, 80.379, 91.1876, 173.0, 125.0),
        ("xSM2_ms85_lhs0.75_T81",         85.0, 0.75, 1.0,  81.0, [0.0, 140.0], [225.0, 0.0], 246.0, 80.379, 91.1876, 173.0, 125.0),
        ("xSM2_ms85_lhs0.81_T61",         85.0, 0.81, 1.0,  61.3, [0.0, 160.0], [240.0, 0.0], 246.0, 80.379, 91.1876, 173.0, 125.0),
        ("xSM2_ms85_lhs0.81_T51",         85.0, 0.81, 1.0,  51.1, [0.0, 168.0], [243.0, 0.0], 246.0, 80.379, 91.1876, 173.0, 125.0),
    ]
    for label, ms, lhs, lss, Tn, p1, p2, v0, mW, mZ, Mt, mh1 in bms:
        model = SingletSMZ2(allowOutOfEquilibriumGluon=False)
        model.updateModel({
            "RGScale": 125.0, "v0": v0, "MW": mW, "MZ": mZ, "Mt": Mt,
            "g3": 1.2279920495357861, "mh1": mh1, "mh2": ms, "lHS": lhs, "lSS": lss,
        })
        tag = label if label in ("xSM_WGdef_ms120_lhs0.90_T100", "xSM1_ms100_lhs0.90_T70", "xSM1_ms100_lhs0.90_T62", "xSM1_ms100_lhs0.90_T52") else None
        try:
            r = run_pair(
                label=label, model=model,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields(p1), phaseLocation2=WallGo.Fields(p2)),
                deriv_settings=ds, collision_dir=coll_dir,
                yt=model.modelParameters["yt"], gs=model.modelParameters["g3"],
                M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4,
                relaxation=0.65, config_ini=ini, save_profile_tag=tag,
            )
        except Exception as e:
            r = {"label": label, "m_s": ms, "lambda_hs": lhs, "T_n": Tn, "error": str(e)}
            print(f"[{label}] ERR: {e}", flush=True)
        r["m_s"] = ms; r["lambda_hs"] = lhs; r["lambda_s"] = lss
        rows.append(r)
        save_rows("xsm_main", rows)


def suite_lighthiggs():
    print("\n================ SUITE: LIGHT HIGGS SM (TopL+TopR+W, N=11 & N=15) ================", flush=True)
    rows = []
    ini = REPO_MODELS / "StandardModel" / "standardModelConfig.ini"
    ds = WallGo.VeffDerivativeSettings(temperatureVariationScale=0.75, fieldValueVariationScale=[50.0])
    pts = [(34.0, 70.5793), (50.0, 83.4251), (70.0, 102.344), (81.0, 113.575)]
    for mH, Tn in pts:
        for N in ([11, 15] if mH in (50.0, 70.0) else [11]):
            coll_dir = REPO_MODELS / "StandardModel" / f"CollisionOutput_N{N}"
            model = StandardModel()
            model.updateModel({"v0": 246.0, "mW": 80.4, "mZ": 91.2, "mt": 174.0, "g3": 1.2279920495357861, "mH": mH})
            try:
                r = run_pair(
                    label=f"LH_mH{int(mH)}_N{N}", model=model,
                    phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([Tn])),
                    deriv_settings=ds, collision_dir=coll_dir,
                    yt=model.modelParameters["yt"], gs=model.modelParameters["g3"],
                    M_grid=30, N_grid=N, include_off_eq=True, mfp_scale=50.0,
                    bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4,
                    relaxation=0.65, config_ini=ini,
                )
            except Exception as e:
                r = {"label": f"LH_mH{int(mH)}_N{N}", "mH": mH, "N_grid": N, "error": str(e)}
                print(f"[LH_mH{int(mH)}_N{N}] ERR: {e}", flush=True)
            r["mH"] = mH
            rows.append(r)
            save_rows("lighthiggs_main", rows)


def suite_convergence():
    print("\n================ SUITE: CONVERGENCE TABLES (M, N, z_max, bvp_tol, mfp) ================", flush=True)
    rows = []
    coll_top = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
    coll_top_21 = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N21"
    ini_xsm = REPO_MODELS / "SingletStandardModel_Z2" / "singletStandardModelZ2Config.ini"
    ds_xsm = WallGo.VeffDerivativeSettings(temperatureVariationScale=10.0, fieldValueVariationScale=[10.0, 10.0])

    # A. xSM default (ms=120, lhs=0.9, Tn=100): M_boltz, z_max, bvp_tol, mfp, N=21
    configs_xsm = [
        ("conv_xSM_M20",       20, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3),
        ("conv_xSM_M30",       30, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3),
        ("conv_xSM_M45",       45, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3),
        ("conv_xSM_M60",       60, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3),
        ("conv_xSM_N21",       30, 21, coll_top_21, 50.0, 20.0, 1e-5, 1e-3),
        ("conv_xSM_z10",       30, 11, coll_top,    50.0, 10.0, 1e-5, 1e-3),
        ("conv_xSM_z40",       30, 11, coll_top,    50.0, 40.0, 1e-5, 1e-3),
        ("conv_xSM_tol1e-4",   30, 11, coll_top,    50.0, 20.0, 1e-4, 1e-3),
        ("conv_xSM_tol1e-6",   30, 11, coll_top,    50.0, 20.0, 1e-6, 5e-4),
        ("conv_xSM_mfp25",     30, 11, coll_top,    25.0, 20.0, 1e-5, 1e-3),
        ("conv_xSM_mfp100",    30, 11, coll_top,   100.0, 20.0, 1e-5, 1e-3),
    ]
    for label, M_g, N_g, cdir, mfp, zf, btol, otol in configs_xsm:
        model = SingletSMZ2(allowOutOfEquilibriumGluon=False)
        model.updateModel({
            "RGScale": 125.0, "v0": 246.0, "MW": 80.379, "MZ": 91.1876, "Mt": 173.0,
            "g3": 1.2279920495357861, "mh1": 125.0, "mh2": 120.0, "lHS": 0.9, "lSS": 1.0,
        })
        try:
            r = run_pair(
                label=label, model=model,
                phase_info=WallGo.PhaseInfo(temperature=100.0, phaseLocation1=WallGo.Fields([0.0, 105.0]), phaseLocation2=WallGo.Fields([195.0, 0.0])),
                deriv_settings=ds_xsm, collision_dir=cdir,
                yt=model.modelParameters["yt"], gs=model.modelParameters["g3"],
                M_grid=M_g, N_grid=N_g, include_off_eq=True, mfp_scale=mfp,
                bvp_tol=btol, z_max_factor=zf, outer_tol=otol, vw_tol=5e-4,
                relaxation=0.65, config_ini=ini_xsm,
            )
        except Exception as e:
            r = {"label": label, "error": str(e)}
            print(f"[{label}] ERR: {e}", flush=True)
        rows.append(r)
        save_rows("convergence", rows)

    # B. SMEFT M=600 strong point: M_boltz = 20, 30, 45, 60; N = 11, 21; tol = 1e-4, 1e-6
    Tc, Tn, phin = SMEFT_TN_TABLE[600]
    ds_sm = WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[10.0])
    for label, M_g, N_g, cdir, mfp, zf, btol, otol in [
        ("conv_SM600_M20",     20, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3),
        ("conv_SM600_M30",     30, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3),
        ("conv_SM600_M45",     45, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3),
        ("conv_SM600_N21",     30, 21, coll_top_21, 50.0, 20.0, 1e-5, 1e-3),
        ("conv_SM600_tol1e-6", 30, 11, coll_top,    50.0, 20.0, 1e-6, 5e-4),
        ("conv_SM600_z40",     30, 11, coll_top,    50.0, 40.0, 1e-5, 1e-3),
    ]:
        m = SMEFTPhi6Model(cutoff_M=600.0, particle_mode="top", include_thermal_mass_in_boltz=False)
        try:
            r = run_pair(
                label=label, model=m,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                deriv_settings=ds_sm, collision_dir=cdir,
                yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                M_grid=M_g, N_grid=N_g, include_off_eq=True, mfp_scale=mfp,
                bvp_tol=btol, z_max_factor=zf, outer_tol=otol, vw_tol=5e-4, relaxation=0.65,
            )
        except Exception as e:
            r = {"label": label, "error": str(e)}
            print(f"[{label}] ERR: {e}", flush=True)
        rows.append(r)
        save_rows("convergence", rows)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--suite", default="all", choices=["limits", "smeft", "smeft_sys", "xsm", "lighthiggs", "convergence", "all"])
    p.add_argument("--recompute-tn", action="store_true")
    args = p.parse_args()
    if args.suite in ("limits", "all"):
        suite_limits()
    if args.suite in ("smeft", "all"):
        suite_smeft(recompute_tn=args.recompute_tn)
    if args.suite in ("smeft_sys", "all"):
        suite_smeft_sys()
    if args.suite in ("xsm", "all"):
        suite_xsm()
    if args.suite in ("lighthiggs", "all"):
        suite_lighthiggs()
    if args.suite in ("convergence", "all"):
        suite_convergence()


if __name__ == "__main__":
    main()
