"""Fast finish for CubicQuartic LTE limit check + SMEFT daisy check + LightHiggs N=11/N=15."""
from __future__ import annotations
import json, pathlib, sys, warnings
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
from models import CubicQuarticTestModel, SMEFTPhi6Model, find_Tc_and_Tn_1d
from run_benchmarks import run_pair, save_rows

def load_json(name):
    p = DATA_DIR / f"{name}.json"
    return json.load(open(p)) if p.exists() else []

def upsert(rows, r):
    for i, x in enumerate(rows):
        if x.get("label") == r.get("label"):
            rows[i] = r; return rows
    rows.append(r); return rows

# 1. Cubic+Quartic LTE limit (fast: outer_tol=5e-4, bvp_tol=1e-5 matches findPlasmaProfilePoint rtol=1e-4!)
cq = CubicQuarticTestModel(D=0.16, E=0.05, lam=0.12, T0=100.0)
Tc, phic, Lc = cq.Tc_and_phic()
lim_rows = load_json("limits_cubic_quartic")
for frac in [0.99, 0.97, 0.94, 0.90, 0.85]:
    lbl = f"CQ_Tn{frac:.2f}Tc"
    if any(x.get("label") == lbl and x.get("ok_exact") for x in lim_rows):
        continue
    Tn = frac * Tc
    try:
        r = run_pair(
            label=lbl, model=cq,
            phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phic])),
            deriv_settings=WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[5.0]),
            collision_dir=None, yt=1.0, gs=1.2, M_grid=30, N_grid=11,
            include_off_eq=False, mfp_scale=20.0, bvp_tol=1e-5, z_max_factor=20.0,
            outer_tol=5e-4, vw_tol=2e-4, try_detonation=False,
        )
        r["Tn_over_Tc"] = frac; r["Lc_Tc"] = Lc * Tc
    except Exception as e:
        r = {"label": lbl, "Tn_over_Tc": frac, "error": str(e)}
        print(f"[{lbl}] ERR: {e}", flush=True)
    lim_rows = upsert(lim_rows, r)
    lim_rows.sort(key=lambda x: -x.get("Tn_over_Tc", 0))
    save_rows("limits_cubic_quartic", lim_rows)

# 2. SMEFT daisy resummation check at M=700, 650, 600
coll_top = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N11"
ds_sm = WallGo.VeffDerivativeSettings(temperatureVariationScale=1.0, fieldValueVariationScale=[10.0])
daisy_rows = load_json("smeft_daisy")
for M in [700, 650, 600]:
    lbl = f"SMEFT_M{M}_daisy"
    if any(x.get("label") == lbl and x.get("ok_exact") for x in daisy_rows):
        continue
    m_d = SMEFTPhi6Model(cutoff_M=M, particle_mode="top", include_thermal_mass_in_boltz=False, daisy_resum=True)
    veff_d = m_d.getEffectivePotential(); veff_d.configureDerivatives(ds_sm)
    Tc_d, Tn_d, phin_d = find_Tc_and_Tn_1d(veff_d, T_low=20.0, T_high=180.0, S_target=140.0)
    print(f"[daisy] M={M}: Tc={Tc_d}, Tn={Tn_d}, phin={phin_d}", flush=True)
    if Tn_d is not None:
        try:
            r = run_pair(
                label=lbl, model=m_d,
                phase_info=WallGo.PhaseInfo(temperature=Tn_d, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin_d])),
                deriv_settings=ds_sm, collision_dir=coll_top,
                yt=m_d.modelParameters["yt"], gs=m_d.modelParameters["g3"],
                M_grid=30, N_grid=11, include_off_eq=True, mfp_scale=50.0,
                bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4, relaxation=0.6,
            )
            r["M_cutoff"] = M; r["T_c"] = Tc_d; r["variant"] = "daisy_recompTn"
        except Exception as e:
            r = {"label": lbl, "M_cutoff": M, "error": str(e)}
            print(f"[{lbl}] ERR: {e}", flush=True)
        daisy_rows = upsert(daisy_rows, r)
        save_rows("smeft_daisy", daisy_rows)

# 3. Extra N-convergence using official precomputed N=21 (top_top) on SMEFT M=600 & M=562 & xSM_WGdef
coll_top_21 = REPO_MODELS / "SingletStandardModel_Z2" / "CollisionOutput_N21"
from run_benchmarks import SMEFT_TN_TABLE
cn_rows = load_json("convergence_N")
for M, relx in [(600, 0.65), (562, 0.55)]:
    lbl = f"convN_SM{M}_N21_M20"
    if any(x.get("label") == lbl and x.get("ok_exact") for x in cn_rows):
        continue
    Tc, Tn, phin = SMEFT_TN_TABLE[M]
    m = SMEFTPhi6Model(cutoff_M=M, particle_mode="top", include_thermal_mass_in_boltz=False)
    try:
        r = run_pair(
            label=lbl, model=m,
            phase_info=WallGo.PhaseInfo(temperature=Tn, phaseLocation1=WallGo.Fields([0.0]), phaseLocation2=WallGo.Fields([phin])),
            deriv_settings=ds_sm, collision_dir=coll_top_21,
            yt=m.modelParameters["yt"], gs=m.modelParameters["g3"],
            M_grid=20, N_grid=21, include_off_eq=True, mfp_scale=50.0,
            bvp_tol=1e-5, z_max_factor=20.0, outer_tol=1e-3, vw_tol=5e-4, relaxation=relx,
        )
        r["M_cutoff"] = M
    except Exception as e:
        r = {"label": lbl, "M_cutoff": M, "error": str(e)}
        print(f"[{lbl}] ERR: {e}", flush=True)
    cn_rows = upsert(cn_rows, r); save_rows("convergence_N", cn_rows)
