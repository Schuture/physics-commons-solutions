"""
Fast Segment 2 jobs B2 (SMEFT systematics + LightHiggs) and C2 (xSM strong + convergence tables).
Runs fast 1-species sweeps first, uses M_grid=20 for 3-species (TopL, TopR, W) Boltzmann solves
(~3.6x faster than M=30 on 1 thread) with explicit M_grid recorded in every CSV/JSON row.
"""

from __future__ import annotations

import argparse
import json
import pathlib
import sys
import warnings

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
from models import SMEFTPhi6Model
from run_benchmarks import SMEFT_TN_TABLE, run_pair, save_rows
from singletStandardModelZ2 import SingletSMZ2
from standardModel import StandardModel


def load_json(name: str) -> list[dict]:
    p = DATA_DIR / f"{name}.json"
    return json.load(open(p)) if p.exists() else []


def upsert_row(rows: list[dict], new_row: dict, key: str = "label") -> list[dict]:
    lbl = new_row[key]
    for i, r in enumerate(rows):
        if r.get(key) == lbl:
            rows[i] = new_row
            return rows
    rows.append(new_row)
    return rows


def job_b2():
    coll_top = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
    coll_ew_11 = REPO_MODELS / "StandardModel" / "CollisionOutput_N11"
    coll_ew_15 = REPO_MODELS / "StandardModel" / "CollisionOutput_N15"
    ds_sm = WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[10.0])

    sys_rows = load_json("smeft_systematics")

    # 1. Fast 1-species thermal mass (m_th on) & collision multiplier (0.5, 2.0) & LTE (off_eq=False)
    for M in [750, 650, 600, 575, 562]:
        Tc, Tn, phin = SMEFT_TN_TABLE[M]
        # top_mth1
        lbl = f"SMEFT_M{M}_top_mth1"
        if not any(r.get("label") == lbl and r.get("ok_exact") for r in sys_rows):
            m = SMEFTPhi6Model(cutoff_M=M, particle_mode="top", include_thermal_mass_in_boltz=True)
            m.set_thermal_mass_temp(Tn)
            try:
                r = run_pair(
                    label=lbl, model=m,
                    phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                    deriv_settings=ds_sm, collision_dir=coll_top,
                    yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                    M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                    bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4, relaxation=0.60,
                )
            except Exception as e:
                r = {"label": lbl, "error": str(e)}
                print(f"[{lbl}] ERR: {e}", flush=True)
            r["M_cutoff"] = M; r["variant"] = "top_mth1"
            sys_rows = upsert_row(sys_rows, r); save_rows("smeft_systematics", sys_rows)

        # coll_mult = 0.5, 2.0
        for cm in [0.5, 2.0]:
            lbl = f"SMEFT_M{M}_top_cm{cm}"
            if any(r.get("label") == lbl and r.get("ok_exact") for r in sys_rows):
                continue
            m = SMEFTPhi6Model(cutoff_M=M, particle_mode="top", include_thermal_mass_in_boltz=False)
            try:
                r = run_pair(
                    label=lbl, model=m,
                    phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                    deriv_settings=ds_sm, collision_dir=coll_top,
                    yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                    M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0 / cm, collision_mult=cm,
                    bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4, relaxation=0.55,
                )
            except Exception as e:
                r = {"label": lbl, "error": str(e)}
                print(f"[{lbl}] ERR: {e}", flush=True)
            r["M_cutoff"] = M; r["variant"] = f"top_cm{cm}"
            sys_rows = upsert_row(sys_rows, r); save_rows("smeft_systematics", sys_rows)

        # LTE (off_eq=False) exact vs tanh (super fast, ~3s each!)
        lbl = f"SMEFT_M{M}_LTE"
        if not any(r.get("label") == lbl and r.get("ok_exact") for r in sys_rows):
            m = SMEFTPhi6Model(cutoff_M=M, particle_mode="top", include_thermal_mass_in_boltz=False)
            try:
                r = run_pair(
                    label=lbl, model=m,
                    phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                    deriv_settings=ds_sm, collision_dir=None,
                    yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                    M_grid=30, N_grid=11, include_off_eq=False, mfp_scale=20.0,
                    bvp_tol=1e-5, z_max_factor=20.0, outer_tol=5e-4, vw_tol=2e-4,
                    try_detonation=False,
                )
            except Exception as e:
                r = {"label": lbl, "error": str(e)}
                print(f"[{lbl}] ERR: {e}", flush=True)
            r["M_cutoff"] = M; r["variant"] = "LTE"
            sys_rows = upsert_row(sys_rows, r); save_rows("smeft_systematics", sys_rows)

    # 2. 3-species top+W (m_th=0 vs m_th=1) at M=750, 625, 575 using M_grid=20 (~3.6x faster!)
    # Also include 1-species top-only at M_grid=20 for exact apples-to-apples comparison
    for M in [750, 625, 575]:
        Tc, Tn, phin = SMEFT_TN_TABLE[M]
        for mth in [False, True]:
            lbl = f"SMEFT_M{M}_topW_mth{int(mth)}_M20"
            if any(r.get("label") == lbl and r.get("ok_exact") for r in sys_rows):
                continue
            m = SMEFTPhi6Model(cutoff_M=M, particle_mode="top_W", include_thermal_mass_in_boltz=mth)
            m.set_thermal_mass_temp(Tn)
            try:
                r = run_pair(
                    label=lbl, model=m,
                    phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                    deriv_settings=ds_sm, collision_dir=coll_ew_11,
                    yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                    M_grid=20, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                    bvp_tol=1e-5, z_max_factor=20.0, outer_tol=2e-3, vw_tol=1e-3, relaxation=0.65,
                )
            except Exception as e:
                r = {"label": lbl, "error": str(e)}
                print(f"[{lbl}] ERR: {e}", flush=True)
            r["M_cutoff"] = M; r["variant"] = f"topW_mth{int(mth)}_M20"
            sys_rows = upsert_row(sys_rows, r); save_rows("smeft_systematics", sys_rows)

    # 3. Light Higgs SM (TopL+TopR+W, M_grid=20, N=11 & check mH=70 N=15)
    print("\n=== LIGHT HIGGS SM (TopL+TopR+W) ===", flush=True)
    ini_lh = REPO_MODELS / "StandardModel" / "standardModelConfig.ini"
    ds_lh = WallGo.VeffDerivativeSettings(temperatureVariationScale=0.75, fieldValueVariationScale=[50.0])
    lh_rows = load_json("lighthiggs_main")
    for mH, Tn, N, Mg in [(70.0, 102.344, 11, 20), (50.0, 83.4251, 11, 20), (34.0, 70.5793, 11, 20), (81.0, 113.575, 11, 20)]:
        lbl = f"LH_mH{int(mH)}_N{N}_M{Mg}"
        cdir = coll_ew_11 if N == 11 else coll_ew_15
        model = StandardModel()
        model.updateModel({"v0": 246.0, "mW": 80.4, "mZ": 91.2, "mt": 174.0, "g3": 1.2279920495357861, "mH": mH})
        try:
            r = run_pair(
                label=lbl, model=model,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([Tn])),
                deriv_settings=ds_lh, collision_dir=cdir,
                yt=model.modelParameters["yt"], gs=model.modelParameters["g3"],
                M_grid=Mg, N_grid=N, include_off_eq=True, mfp_scale=50.0,
                bvp_tol=1e-5, z_max_factor=20.0, outer_tol=2e-3, vw_tol=1e-3, relaxation=0.65,
                config_ini=ini_lh,
            )
        except Exception as e:
            r = {"label": lbl, "mH": mH, "N_grid": N, "error": str(e)}
            print(f"[{lbl}] ERR: {e}", flush=True)
        r["mH"] = mH
        lh_rows = upsert_row(lh_rows, r); save_rows("lighthiggs_main", lh_rows)


def job_c2():
    coll_top = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
    coll_top_21 = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N21"
    ini_xsm = REPO_MODELS / "SingletStandardModel_Z2" / "singletStandardModelZ2Config.ini"
    ds_xsm = WallGo.VeffDerivativeSettings(temperatureVariationScale=10.0, fieldValueVariationScale=[10.0, 10.0])
    ds_sm = WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[10.0])

    # 1. Fast SMEFT M=600 & M=562 convergence FIRST (crucial for trunc_exact=0.13 check!)
    print("\n=== CONVERGENCE: SMEFT M=600 & M=562 ===", flush=True)
    cs_rows = load_json("convergence_smeft")
    sm_conv = [
        (600, "conv_SM600_M20",     20, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_M30",     30, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_M45",     45, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_M60",     60, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_z5",      30, 11, coll_top,    50.0,  5.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_z10",     30, 11, coll_top,    50.0, 10.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_z40",     30, 11, coll_top,    50.0, 40.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_tol1e-4", 30, 11, coll_top,    50.0, 20.0, 1e-4, 2e-3, 1e-3, 0.65),
        (600, "conv_SM600_tol1e-6", 30, 11, coll_top,    50.0, 20.0, 1e-6, 5e-4, 2e-4, 0.65),
        (600, "conv_SM600_mfp25",   30, 11, coll_top,    25.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_mfp100",  30, 11, coll_top,   100.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        (562, "conv_SM562_M20",     20, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.55),
        (562, "conv_SM562_M45",     45, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.55),
        (562, "conv_SM562_M60",     60, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.55),
    ]
    for M, label, M_g, N_g, cdir, mfp, zf, btol, otol, vtol, relx in sm_conv:
        if any(r.get("label") == label and r.get("ok_exact") for r in cs_rows):
            continue
        Tc, Tn, phin = SMEFT_TN_TABLE[M]
        m = SMEFTPhi6Model(cutoff_M=M, particle_mode="top", include_thermal_mass_in_boltz=False)
        try:
            r = run_pair(
                label=label, model=m,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                deriv_settings=ds_sm, collision_dir=cdir,
                yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                M_grid=M_g, N_grid=N_g, include_off_eq=True, mfp_scale=mfp,
                bvp_tol=btol, z_max_factor=zf, outer_tol=otol, vw_tol=vtol, relaxation=relx,
            )
        except Exception as e:
            r = {"label": label, "error": str(e)}
            print(f"[{label}] ERR: {e}", flush=True)
        r["M_cutoff"] = M
        cs_rows = upsert_row(cs_rows, r); save_rows("convergence_smeft", cs_rows)

    # 2. Remaining Z2-xSM points (with healthy standard tolerances, checking detonation branch too!)
    print("\n=== REMAINING Z2-xSM POINTS ===", flush=True)
    xrows = load_json("xsm_main")
    bms = [
        ("xSM1_ms100_lhs0.75_T103", 100.0, 0.75, 1.0, 103.1, [0.0, 105.0], [190.0, 0.0], 1e-5, 1e-3, 5e-4, 0.60, None),
        ("xSM1_ms100_lhs0.80_T88",  100.0, 0.80, 1.0,  88.1, [0.0, 125.0], [218.0, 0.0], 1e-5, 1e-3, 5e-4, 0.60, None),
        ("xSM1_ms100_lhs0.90_T75",  100.0, 0.90, 1.0,  75.5, [0.0, 145.0], [232.0, 0.0], 1e-5, 1e-3, 5e-4, 0.60, "xSM1_ms100_lhs0.90_T75"),
        ("xSM1_ms100_lhs0.90_T70",  100.0, 0.90, 1.0,  70.0, [0.0, 152.0], [236.0, 0.0], 1e-5, 1e-3, 5e-4, 0.55, "xSM1_ms100_lhs0.90_T70"),
        ("xSM1_ms100_lhs0.90_T62",  100.0, 0.90, 1.0,  62.0, [0.0, 160.0], [240.0, 0.0], 1e-5, 1e-3, 5e-4, 0.50, "xSM1_ms100_lhs0.90_T62"),
        ("xSM1_ms100_lhs0.90_T52",  100.0, 0.90, 1.0,  51.7, [0.0, 168.0], [243.0, 0.0], 1e-5, 1e-3, 5e-4, 0.50, "xSM1_ms100_lhs0.90_T52"),
        ("xSM2_ms85_lhs0.75_T81",    85.0, 0.75, 1.0,  81.0, [0.0, 140.0], [225.0, 0.0], 1e-5, 1e-3, 5e-4, 0.55, None),
        ("xSM2_ms85_lhs0.81_T61",    85.0, 0.81, 1.0,  61.3, [0.0, 160.0], [240.0, 0.0], 1e-5, 1e-3, 5e-4, 0.50, None),
        ("xSM2_ms85_lhs0.81_T51",    85.0, 0.81, 1.0,  51.1, [0.0, 168.0], [243.0, 0.0], 1e-5, 1e-3, 5e-4, 0.50, None),
    ]
    for label, ms, lhs, lss, Tn, p1, p2, btol, otol, vtol, relx, tag in bms:
        model = SingletSMZ2(allowOutOfEquilibriumGluon=False)
        model.updateModel({
            "RGScale": 125.0, "v0": 246.0, "MW": 80.379, "MZ": 91.1876, "Mt": 173.0,
            "g3": 1.2279920495357861, "mh1": 125.0, "mh2": ms, "lHS": lhs, "lSS": lss,
        })
        try:
            r = run_pair(
                label=label, model=model,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields(p1), phaseLocation2=WallGo.Fields(p2)),
                deriv_settings=ds_xsm, collision_dir=coll_top,
                yt=model.modelParameters["yt"], gs=model.modelParameters["g3"],
                M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                bvp_tol=btol, z_max_factor=20.0, outer_tol=otol, vw_tol=vtol,
                relaxation=relx, config_ini=ini_xsm, save_profile_tag=tag, try_detonation=True,
            )
        except Exception as e:
            r = {"label": label, "m_s": ms, "lambda_hs": lhs, "T_n": Tn, "error": str(e)}
            print(f"[{label}] ERR: {e}", flush=True)
        r["m_s"] = ms; r["lambda_hs"] = lhs; r["lambda_s"] = lss
        xrows = upsert_row(xrows, r); save_rows("xsm_main", xrows)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--job", required=True, choices=["b2", "c2"])
    args = p.parse_args()
    if args.job == "b2":
        job_b2()
    elif args.job == "c2":
        job_c2()


if __name__ == "__main__":
    main()
