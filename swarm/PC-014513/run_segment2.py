"""
Segment 2 runner for PC-014513 (3 independent single-threaded jobs).
Saves incrementally to submission/PC-014513/data/ without overwriting prior verified rows.

Usage (with OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1):
  .tmp/PC-014513/venv/bin/python submission/PC-014513/run_segment2.py --job a
  .tmp/PC-014513/venv/bin/python submission/PC-014513/run_segment2.py --job b
  .tmp/PC-014513/venv/bin/python submission/PC-014513/run_segment2.py --job c
  .tmp/PC-014513/venv/bin/python submission/PC-014513/run_segment2.py --job conv_extra
"""

from __future__ import annotations

import argparse
import csv
import json
import pathlib
import sys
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
from models import CubicQuarticTestModel, SMEFTPhi6Model, find_Tc_and_Tn_1d
from run_benchmarks import SMEFT_TN_TABLE, run_pair, save_rows
from singletStandardModelZ2 import SingletSMZ2
from standardModel import StandardModel


def load_json(name: str) -> list[dict]:
    p = DATA_DIR / f"{name}.json"
    if p.exists():
        return json.load(open(p))
    return []


def upsert_row(rows: list[dict], new_row: dict, key: str = "label") -> list[dict]:
    lbl = new_row[key]
    for i, r in enumerate(rows):
        if r.get(key) == lbl:
            rows[i] = new_row
            return rows
    rows.append(new_row)
    return rows


def job_a():
    """Tighten SMEFT_M570, finish M=562 profile + M=560,558 (+ probe M=556,554), and run Cubic+Quartic LTE limits."""
    coll_top = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
    ds_sm = WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[10.0])

    # 1. SMEFT remaining / tightened points (merge into smeft_main)
    rows = load_json("smeft_main")
    specs = [
        (570, 0.35, 5e-4, 2e-4, 1e-6, None),
        (562, 0.60, 1e-3, 5e-4, 1e-5, "smeft_M562"),
        (560, 0.50, 1e-3, 5e-4, 1e-5, "smeft_M560"),
        (558, 0.45, 1e-3, 5e-4, 1e-5, "smeft_M558"),
    ]
    for M, relx, otol, vtol, btol, tag in specs:
        m = SMEFTPhi6Model(cutoff_M=M, particle_mode="top", include_thermal_mass_in_boltz=False)
        Tc, Tn, phin = SMEFT_TN_TABLE[M]
        try:
            r = run_pair(
                label=f"SMEFT_M{M}_top",
                model=m,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                deriv_settings=ds_sm, collision_dir=coll_top,
                yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                bvp_tol=btol, z_max_factor=20.0, outer_tol=otol, vw_tol=vtol,
                relaxation=relx, try_detonation=True, save_profile_tag=tag,
            )
            if M == 570 and not r.get("ok_exact", False):
                # One more try with stronger under-relaxation
                r = run_pair(
                    label=f"SMEFT_M{M}_top",
                    model=m,
                    phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                    deriv_settings=ds_sm, collision_dir=coll_top,
                    yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                    M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                    bvp_tol=1e-6, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4,
                    relaxation=0.25, try_detonation=True, save_profile_tag=tag,
                )
        except Exception as e:
            r = {"label": f"SMEFT_M{M}_top", "M_cutoff": M, "T_c": Tc, "T_n": Tn, "error": str(e)}
            print(f"[SMEFT_M{M}_top] ERR: {e}", flush=True)
        r["M_cutoff"] = M
        r["T_c"] = Tc
        rows = upsert_row(rows, r)
        rows.sort(key=lambda x: -x.get("M_cutoff", 0))
        save_rows("smeft_main", rows)

    # Probe even stronger SMEFT cutoffs M=556, 554
    for M in [556, 554]:
        m = SMEFTPhi6Model(cutoff_M=M, particle_mode="top", include_thermal_mass_in_boltz=False)
        veff = m.getEffectivePotential()
        veff.configureDerivatives(ds_sm)
        Tc, Tn, phin = find_Tc_and_Tn_1d(veff, T_low=10.0, T_high=100.0, S_target=140.0)
        print(f"[probe] M={M}: Tc={Tc}, Tn={Tn}, phin={phin}", flush=True)
        if Tn is not None:
            try:
                r = run_pair(
                    label=f"SMEFT_M{M}_top",
                    model=m,
                    phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                    deriv_settings=ds_sm, collision_dir=coll_top,
                    yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                    M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                    bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4,
                    relaxation=0.45, try_detonation=True, save_profile_tag=f"smeft_M{M}",
                )
            except Exception as e:
                r = {"label": f"SMEFT_M{M}_top", "M_cutoff": M, "T_c": Tc, "T_n": Tn, "error": str(e)}
                print(f"[SMEFT_M{M}_top] ERR: {e}", flush=True)
            r["M_cutoff"] = M; r["T_c"] = Tc
            rows = upsert_row(rows, r)
            rows.sort(key=lambda x: -x.get("M_cutoff", 0))
            save_rows("smeft_main", rows)

    # 2. Cubic+Quartic exact tanh limit as Tn -> Tc in LTE (verify |vw_ex - vw_tanh| -> 0 & R_rms_tanh -> 0)
    print("\n=== CUBIC+QUARTIC LTE LIMIT CHECK ===", flush=True)
    cq = CubicQuarticTestModel(D=0.16, E=0.05, lam=0.12, T0=100.0)
    Tc, phic, Lc = cq.Tc_and_phic()
    lim_rows = []
    for frac in [0.99, 0.97, 0.94, 0.90, 0.85]:
        Tn = frac * Tc
        try:
            r = run_pair(
                label=f"CQ_Tn{frac:.2f}Tc",
                model=cq,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phic])),
                deriv_settings=WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[5.0]),
                collision_dir=None, yt=1.0, gs=1.2, M_grid=30, N_grid=11,
                include_off_eq=False, mfp_scale=20.0, bvp_tol=1e-6, z_max_factor=20.0,
                outer_tol=1e-5, vw_tol=2e-4, try_detonation=False,
            )
            r["Tn_over_Tc"] = frac
            r["Lc_Tc"] = Lc * Tc
            lim_rows.append(r)
        except Exception as e:
            lim_rows.append({"label": f"CQ_Tn{frac:.2f}Tc", "Tn_over_Tc": frac, "error": str(e)})
            print(f"[CQ_Tn{frac:.2f}Tc] ERR: {e}", flush=True)
        save_rows("limits_cubic_quartic", lim_rows)

    # 3. Also test daisy_resum=True vs False on SMEFT M=650, 600 (fixed T_n sensitivity + recomputed T_n)
    daisy_rows = []
    for M in [700, 650, 600]:
        m_d = SMEFTPhi6Model(cutoff_M=M, particle_mode="top", include_thermal_mass_in_boltz=False, daisy_resum=True)
        veff_d = m_d.getEffectivePotential()
        veff_d.configureDerivatives(ds_sm)
        Tc_d, Tn_d, phin_d = find_Tc_and_Tn_1d(veff_d, T_low=20.0, T_high=180.0, S_target=140.0)
        if Tn_d is not None:
            try:
                r = run_pair(
                    label=f"SMEFT_M{M}_daisy",
                    model=m_d,
                    phase_info=WallGo.PhaseInfo(temperature=Tn_d, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin_d])),
                    deriv_settings=ds_sm, collision_dir=coll_top,
                    yt=m_d.modelParameters["yt"], gs=m_d.modelParameters["g3"],
                    M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                    bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4, relaxation=0.6,
                )
                r["M_cutoff"] = M; r["T_c"] = Tc_d; r["variant"] = "daisy_recompTn"
                daisy_rows.append(r)
            except Exception as e:
                daisy_rows.append({"label": f"SMEFT_M{M}_daisy", "M_cutoff": M, "error": str(e)})
        save_rows("smeft_daisy", daisy_rows)


def job_b():
    """SMEFT systematics (top+W, thermal masses on/off, coll_mult 0.5/2.0, LTE exact vs tanh) + LightHiggs N=11 vs N=15."""
    coll_top = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
    coll_ew = REPO_MODELS / "StandardModel" / "CollisionOutput_N11"
    ds_sm = WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[10.0])

    sys_rows = load_json("smeft_systematics")
    for M in [750, 650, 600, 575, 562]:
        Tc, Tn, phin = SMEFT_TN_TABLE[M]
        # top + W, m_th = False and True
        for mth in [False, True]:
            lbl = f"SMEFT_M{M}_topW_mth{int(mth)}"
            if any(r.get("label") == lbl and r.get("ok_exact") for r in sys_rows):
                continue
            m = SMEFTPhi6Model(cutoff_M=M, particle_mode="top_W", include_thermal_mass_in_boltz=mth)
            m.set_thermal_mass_temp(Tn)
            try:
                r = run_pair(
                    label=lbl, model=m,
                    phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                    deriv_settings=ds_sm, collision_dir=coll_ew,
                    yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                    M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                    bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4, relaxation=0.55,
                )
            except Exception as e:
                r = {"label": lbl, "error": str(e)}
                print(f"[{lbl}] ERR: {e}", flush=True)
            r["M_cutoff"] = M; r["variant"] = f"topW_mth{int(mth)}"
            sys_rows = upsert_row(sys_rows, r)
            save_rows("smeft_systematics", sys_rows)

        # top-only with thermal mass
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
                    bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4, relaxation=0.55,
                )
            except Exception as e:
                r = {"label": lbl, "error": str(e)}
                print(f"[{lbl}] ERR: {e}", flush=True)
            r["M_cutoff"] = M; r["variant"] = "top_mth1"
            sys_rows = upsert_row(sys_rows, r)
            save_rows("smeft_systematics", sys_rows)

        # collision multiplier 0.5 and 2.0 (top-only, m_th=0)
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
            sys_rows = upsert_row(sys_rows, r)
            save_rows("smeft_systematics", sys_rows)

    # Light Higgs SM (TopL + TopR + W, N=11 & N=15)
    print("\n=== LIGHT HIGGS SM (TopL+TopR+W, N=11 & N=15) ===", flush=True)
    ini_lh = REPO_MODELS / "StandardModel" / "standardModelConfig.ini"
    ds_lh = WallGo.VeffDerivativeSettings(temperatureVariationScale=0.75, fieldValueVariationScale=[50.0])
    lh_rows = load_json("lighthiggs_main")
    for mH, Tn, Ns in [(34.0, 70.5793, [11]), (50.0, 83.4251, [11, 15]), (70.0, 102.344, [11, 15]), (81.0, 113.575, [11])]:
        for N in Ns:
            lbl = f"LH_mH{int(mH)}_N{N}"
            cdir = REPO_MODELS / "StandardModel" / f"CollisionOutput_N{N}"
            model = StandardModel()
            model.updateModel({"v0": 246.0, "mW": 80.4, "mZ": 91.2, "mt": 174.0, "g3": 1.2279920495357861, "mH": mH})
            try:
                r = run_pair(
                    label=lbl, model=model,
                    phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([Tn])),
                    deriv_settings=ds_lh, collision_dir=cdir,
                    yt=model.modelParameters["yt"], gs=model.modelParameters["g3"],
                    M_grid=30, N_grid=N, include_off_eq=True, mfp_scale=50.0,
                    bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4,
                    relaxation=0.6, config_ini=ini_lh,
                )
            except Exception as e:
                r = {"label": lbl, "mH": mH, "N_grid": N, "error": str(e)}
                print(f"[{lbl}] ERR: {e}", flush=True)
            r["mH"] = mH
            lh_rows = upsert_row(lh_rows, r)
            save_rows("lighthiggs_main", lh_rows)


def job_c():
    """Tighten xSM1_T103, finish remaining xSM points (incl. alpha_n up to 0.118), and run convergence tables."""
    coll_top = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
    coll_top_21 = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N21"
    ini_xsm = REPO_MODELS / "SingletStandardModel_Z2" / "singletStandardModelZ2Config.ini"
    ds_xsm = WallGo.VeffDerivativeSettings(temperatureVariationScale=10.0, fieldValueVariationScale=[10.0, 10.0])

    # 1. Finish / tighten xsm_main
    xrows = load_json("xsm_main")
    bms = [
        ("xSM1_ms100_lhs0.75_T103", 100.0, 0.75, 1.0, 103.1, [0.0, 105.0], [190.0, 0.0], 1e-6, 3e-4, 2e-4, 0.55, None),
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
        xrows = upsert_row(xrows, r)
        save_rows("xsm_main", xrows)

    # 2. Core convergence tables (xSM_WGdef & SMEFT_M600 & SMEFT_M562)
    print("\n=== CONVERGENCE TABLES ===", flush=True)
    crows = load_json("convergence")
    # xSM_WGdef: M in {20, 30, 45, 60}, N in {11, 21}, z_max in {5, 10, 20, 40}, bvp_tol in {1e-4, 1e-5, 1e-6}, mfp in {25, 50, 100}
    xsm_conv = [
        ("conv_xSM_M20",     20, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4),
        ("conv_xSM_M30",     30, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4),
        ("conv_xSM_M45",     45, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4),
        ("conv_xSM_M60",     60, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4),
        ("conv_xSM_N21",     30, 21, coll_top_21, 50.0, 20.0, 1e-5, 1e-3, 5e-4),
        ("conv_xSM_z5",      30, 11, coll_top,    50.0,  5.0, 1e-5, 1e-3, 5e-4),
        ("conv_xSM_z10",     30, 11, coll_top,    50.0, 10.0, 1e-5, 1e-3, 5e-4),
        ("conv_xSM_z40",     30, 11, coll_top,    50.0, 40.0, 1e-5, 1e-3, 5e-4),
        ("conv_xSM_tol1e-4", 30, 11, coll_top,    50.0, 20.0, 1e-4, 2e-3, 1e-3),
        ("conv_xSM_tol1e-6", 30, 11, coll_top,    50.0, 20.0, 1e-6, 5e-4, 2e-4),
        ("conv_xSM_mfp25",   30, 11, coll_top,    25.0, 20.0, 1e-5, 1e-3, 5e-4),
        ("conv_xSM_mfp100",  30, 11, coll_top,   100.0, 20.0, 1e-5, 1e-3, 5e-4),
    ]
    for label, M_g, N_g, cdir, mfp, zf, btol, otol, vtol in xsm_conv:
        if any(r.get("label") == label and r.get("ok_exact") for r in crows):
            continue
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
                bvp_tol=btol, z_max_factor=zf, outer_tol=otol, vw_tol=vtol,
                relaxation=0.65, config_ini=ini_xsm,
            )
        except Exception as e:
            r = {"label": label, "error": str(e)}
            print(f"[{label}] ERR: {e}", flush=True)
        crows = upsert_row(crows, r)
        save_rows("convergence", crows)


def job_conv_extra():
    """SMEFT M=600 & M=562 convergence (M=20,30,45,60,90,120; N=11,21; z_max=5,10,20,40; bvp_tol=1e-4,1e-5,1e-6)."""
    coll_top = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
    coll_top_21 = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N21"
    ds_sm = WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[10.0])
    crows = load_json("convergence_smeft")

    specs = [
        # M=600 (alpha_n=0.0275, deflagration)
        (600, "conv_SM600_M20",     20, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_M30",     30, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_M45",     45, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_M60",     60, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_N21",     30, 21, coll_top_21, 50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_z5",      30, 11, coll_top,    50.0,  5.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_z10",     30, 11, coll_top,    50.0, 10.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_z40",     30, 11, coll_top,    50.0, 40.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_tol1e-4", 30, 11, coll_top,    50.0, 20.0, 1e-4, 2e-3, 1e-3, 0.65),
        (600, "conv_SM600_tol1e-6", 30, 11, coll_top,    50.0, 20.0, 1e-6, 5e-4, 2e-4, 0.65),
        (600, "conv_SM600_mfp25",   30, 11, coll_top,    25.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        (600, "conv_SM600_mfp100",  30, 11, coll_top,   100.0, 20.0, 1e-5, 1e-3, 5e-4, 0.65),
        # M=562 (alpha_n=0.1046, strong hybrid, trunc_exact=0.129 at M=30, N=11!)
        (562, "conv_SM562_M45",     45, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.55),
        (562, "conv_SM562_M60",     60, 11, coll_top,    50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.55),
        (562, "conv_SM562_N21",     30, 21, coll_top_21, 50.0, 20.0, 1e-5, 1e-3, 5e-4, 0.55),
    ]
    for M, label, M_g, N_g, cdir, mfp, zf, btol, otol, vtol, relx in specs:
        if any(r.get("label") == label and r.get("ok_exact") for r in crows):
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
        crows = upsert_row(crows, r)
        save_rows("convergence_smeft", crows)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--job", required=True, choices=["a", "b", "c", "conv_extra"])
    args = p.parse_args()
    if args.job == "a":
        job_a()
    elif args.job == "b":
        job_b()
    elif args.job == "c":
        job_c()
    elif args.job == "conv_extra":
        job_conv_extra()


if __name__ == "__main__":
    main()
