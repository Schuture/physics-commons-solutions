"""
Extra high-alpha_n N=21 spectral convergence checks for Z2-xSM (where trunc_exact ~ 0.128 at N=11),
testing whether the 8x tanh-shift amplification seen in phi^6 SMEFT M=562 (N=11->21) also occurs
in two-field Z2-xSM! Also runs a quick M=30 check for LightHiggs mH=34.
Writes to data/extra_n21_xsm.{csv,json}.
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
from run_benchmarks import run_pair, save_rows
from singletStandardModelZ2 import SingletSMZ2
from standardModel import StandardModel


def main():
    coll_21 = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N21"
    coll_ew_11 = REPO_MODELS / "StandardModel" / "CollisionOutput_N11"
    ini_xsm = REPO_MODELS / "SingletStandardModel_Z2" / "singletStandardModelZ2Config.ini"
    ini_lh = REPO_MODELS / "StandardModel" / "standardModelConfig.ini"
    ds_xsm = WallGo.VeffDerivativeSettings(temperatureVariationScale=10.0, fieldValueVariationScale=[10.0, 10.0])
    ds_lh = WallGo.VeffDerivativeSettings(temperatureVariationScale=0.75, fieldValueVariationScale=[50.0])

    out_j = DATA_DIR / "extra_n21_xsm.json"
    rows = json.load(open(out_j)) if out_j.exists() else []

    for lbl, ms, lhs, lss, Tn, p1, p2 in [
        ("xSM1_ms100_lhs0.90_T52_N21_M20", 100.0, 0.90, 1.0, 51.7, [0.0, 168.0], [243.0, 0.0]),
        ("xSM1_ms100_lhs0.90_T62_N21_M20", 100.0, 0.90, 1.0, 62.0, [0.0, 160.0], [240.0, 0.0]),
    ]:
        model = SingletSMZ2(allowOutOfEquilibriumGluon=False)
        model.updateModel({
            "RGScale": 125.0, "v0": 246.0, "MW": 80.379, "MZ": 91.1876, "Mt": 173.0,
            "g3": 1.2279920495357861, "mh1": 125.0, "mh2": ms, "lHS": lhs, "lSS": lss,
        })
        try:
            r = run_pair(
                label=lbl, model=model,
                phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields(p1), phaseLocation2=WallGo.Fields(p2)),
                deriv_settings=ds_xsm, collision_dir=coll_21,
                yt=model.modelParameters["yt"], gs=model.modelParameters["g3"],
                M_grid=20, N_grid=21, include_off_eq=True, mfp_scale=50.0,
                bvp_tol=1e-5, z_max_factor=20.0, outer_tol=3e-4, vw_tol=1e-4,
                relaxation=0.50, config_ini=ini_xsm, try_detonation=False,
            )
        except Exception as e:
            r = {"label": lbl, "error": str(e)}
            print(f"[{lbl}] ERR: {e}", flush=True)
        rows.append(r)
        save_rows("extra_n21_xsm", rows)

    # Also check M=30 for LightHiggs mH=34 (confirming M=20 vs M=30 convergence)
    model = StandardModel()
    model.updateModel({"v0": 246.0, "mW": 80.4, "mZ": 91.2, "mt": 174.0, "g3": 1.2279920495357861, "mH": 34.0})
    lbl = "LH_mH34_N11_M30"
    try:
        r = run_pair(
            label=lbl, model=model,
            phase_info=WallGo.PhaseInfo(temperature=70.5793, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([70.5793])),
            deriv_settings=ds_lh, collision_dir=coll_ew_11,
            yt=model.modelParameters["yt"], gs=model.modelParameters["g3"],
            M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
            bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=3e-4,
            relaxation=0.60, config_ini=ini_lh, try_detonation=False,
        )
    except Exception as e:
        r = {"label": lbl, "error": str(e)}
        print(f"[{lbl}] ERR: {e}", flush=True)
    rows.append(r)
    save_rows("extra_n21_xsm", rows)
    print("=== EXTRA N=21 xSM & LH M=30 COMPLETE ===", flush=True)


if __name__ == "__main__":
    main()
