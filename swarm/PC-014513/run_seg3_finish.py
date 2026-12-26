"""
Lean resume of remaining Segment 3 checks (skipping stalled conv_xSM_tol1e-6):
  1. conv_xSM_mfp25, conv_xSM_mfp100, conv_xSM_N21_M20 -> convergence_xsm.{csv,json}
  2. SMEFT_M560_topW_mth0_M20 (alpha_n=0.1227, top-only runaway) -> extra_probes.{csv,json}
  3. convN_SM575_N21_M20 (alpha_n=0.0537, trunc=0.130 at N=11) -> convergence_N.{csv,json}
  4. LH_mH70_N15_M20 (StandardModel/CollisionOutput_N15) -> extra_probes.{csv,json}
"""

from __future__ import annotations

import json
import pathlib
import sys
import warnings

warnings.filterwarnings("ignore", category=RuntimeWarning)

HERE = pathlib.Path(__file__).resolve().parent
ROOT = HERE.parents[1]
REPO_MODELS = ROOT / ".tmp" / "PC-014513" / "WallGo_repo" / "Models"
DATA_DIR = HERE / "data"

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


def main():
    coll_11 = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
    coll_21 = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N21"
    coll_ew_11 = REPO_MODELS / "StandardModel" / "CollisionOutput_N11"
    coll_ew_15 = REPO_MODELS / "StandardModel" / "CollisionOutput_N15"
    ini_xsm = REPO_MODELS / "SingletStandardModel_Z2" / "singletStandardModelZ2Config.ini"
    ini_lh = REPO_MODELS / "StandardModel" / "standardModelConfig.ini"
    ds_xsm = WallGo.VeffDerivativeSettings(temperatureVariationScale=10.0, fieldValueVariationScale=[10.0, 10.0])
    ds_sm = WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[10.0])
    ds_lh = WallGo.VeffDerivativeSettings(temperatureVariationScale=0.75, fieldValueVariationScale=[50.0])

    # 1. xSM convergence (mfp25, mfp100, N21_M20)
    cx = load_json("convergence_xsm")
    for lbl, M_g, N_g, cdir, mfp in [
        ("conv_xSM_mfp25",   30, 11, coll_11,  25.0),
        ("conv_xSM_mfp100",  30, 11, coll_11, 100.0),
        ("conv_xSM_N21_M20", 20, 21, coll_21,  50.0),
    ]:
        if any(r.get("label") == lbl and r.get("ok_exact") for r in cx):
            continue
        model = SingletSMZ2(allowOutOfEquilibriumGluon=False)
        model.updateModel({
            "RGScale": 125.0, "v0": 246.0, "MW": 80.379, "MZ": 91.1876, "Mt": 173.0,
            "g3": 1.2279920495357861, "mh1": 125.0, "mh2": 120.0, "lHS": 0.90, "lSS": 1.0,
        })
        try:
            r = run_pair(
                label=lbl, model=model,
                phase_info=WallGo.PhaseInfo(temperature=100.0, phaseLocation1=WallGo.Fields([0.0, 110.0]), phaseLocation2=WallGo.Fields([200.0, 0.0])),
                deriv_settings=ds_xsm, collision_dir=cdir,
                yt=model.modelParameters["yt"], gs=model.modelParameters["g3"],
                M_grid=M_g, N_grid=N_g, include_off_eq=True, mfp_scale=mfp,
                bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4,
                relaxation=0.60, config_ini=ini_xsm, try_detonation=False,
            )
        except Exception as e:
            r = {"label": lbl, "error": str(e)}
            print(f"[{lbl}] ERR: {e}", flush=True)
        cx = upsert_row(cx, r); save_rows("convergence_xsm", cx)

    # 2. SMEFT M=560 top+W (alpha_n=0.1227, runaway in top-only)
    ep = load_json("extra_probes")
    lbl = "SMEFT_M560_topW_mth0_M20"
    if not any(r.get("label") == lbl and r.get("ok_exact") for r in ep):
        Tc, Tn, phin = SMEFT_TN_TABLE[560]
        m = SMEFTPhi6Model(cutoff_M=560, particle_mode="top_W", include_thermal_mass_in_boltz=False)
        try:
            r = run_pair(
                label=lbl, model=m,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                deriv_settings=ds_sm, collision_dir=coll_ew_11,
                yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                M_grid=20, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4, relaxation=0.55,
            )
        except Exception as e:
            r = {"label": lbl, "error": str(e)}
            print(f"[{lbl}] ERR: {e}", flush=True)
        r["M_cutoff"] = 560
        ep = upsert_row(ep, r); save_rows("extra_probes", ep)

    # 3. SMEFT M=575 N=21 M=20 (trunc=0.130 at N=11)
    cn = load_json("convergence_N")
    lbl = "convN_SM575_N21_M20"
    if not any(r.get("label") == lbl and r.get("ok_exact") for r in cn):
        Tc, Tn, phin = SMEFT_TN_TABLE[575]
        m = SMEFTPhi6Model(cutoff_M=575, particle_mode="top", include_thermal_mass_in_boltz=False)
        try:
            r = run_pair(
                label=lbl, model=m,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
                deriv_settings=ds_sm, collision_dir=coll_21,
                yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
                M_grid=20, N_grid=21, include_off_eq=True, mfp_scale=50.0,
                bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4, relaxation=0.50,
            )
        except Exception as e:
            r = {"label": lbl, "error": str(e)}
            print(f"[{lbl}] ERR: {e}", flush=True)
        r["M_cutoff"] = 575
        cn = upsert_row(cn, r); save_rows("convergence_N", cn)

    # 4. LightHiggs mH=70 N=15 M=20
    lbl = "LH_mH70_N15_M20"
    if not any(r.get("label") == lbl and r.get("ok_exact") for r in ep):
        model = StandardModel()
        model.updateModel({"v0": 246.0, "mW": 80.4, "mZ": 91.2, "mt": 174.0, "g3": 1.2279920495357861, "mH": 70.0})
        try:
            r = run_pair(
                label=lbl, model=model,
                phase_info=WallGo.PhaseInfo(temperature=102.344, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([102.344])),
                deriv_settings=ds_lh, collision_dir=coll_ew_15,
                yt=model.modelParameters["yt"], gs=model.modelParameters["g3"],
                M_grid=20, N_grid=15, include_off_eq=True, mfp_scale=50.0,
                bvp_tol=1e-5, z_max_factor=20.0, outer_tol=2e-3, vw_tol=5e-4, relaxation=0.60,
                config_ini=ini_lh, try_detonation=False,
            )
        except Exception as e:
            r = {"label": lbl, "error": str(e)}
            print(f"[{lbl}] ERR: {e}", flush=True)
        r["mH"] = 70.0
        ep = upsert_row(ep, r); save_rows("extra_probes", ep)

    print("=== SEG3 FINISH COMPLETE ===", flush=True)


if __name__ == "__main__":
    main()
