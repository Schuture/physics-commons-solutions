"""
finish_f90sad.py — Resume ONLY the missing E-field perturbations (Ex±, Ez±) for
F90_sad.json (all strains xx, zz, xy, xz already completed and checkpointed!).
"""
import os, sys, json
import numpy as np
os.environ.setdefault("OMP_NUM_THREADS", "4")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "4")
os.environ.setdefault("MKL_NUM_THREADS", "4")

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from cluster_pipeline import run_x2c_point, DR2_NOMINAL, AU_EFIELD_TO_V_M
from run_all_clusters import build_embedded_defect, OUT_DIR
from run_sym_clusters import SWAP_XY, _apply_sym_efield, save_ckpt

path = os.path.join(OUT_DIR, "F90_sad.json")
with open(path) as f:
    payload = json.load(f)

assert set(payload.get("partial_strains_done", [])) == {"xx", "zz", "xy", "xz"}, payload.get("partial_strains_done")
assert "du_dE_MHz_per_VA" not in payload, "E-fields already present!"

basis = payload["basis"]
xc = payload["xc"]
H = payload["half_cells"]
nf = payload["n_qm_f"]
grids_level = payload["grids_level"]
efield_au = payload["efield_au"]
AU_EF_TO_V_A = AU_EFIELD_TO_V_M * 1e-10

qm0, qch, mm0, mq0, _ = build_embedded_defect("F90_sad", n_qm_f=nf, half_cells=H)
# Compute equilibrium dm0 once for warm start (also cross-checks C4!)
res0, dm0 = run_x2c_point(qm0, qch, basis, mm0, mq0, xc=xc, grids_level=grids_level, beta=2.5)
dC4_chk = res0["C4_mhz_fm2"] - payload["eq"]["C4_mhz_fm2"]
print(f"[F90_sad resume EQ] t={res0['wall_s']:.1f}s dC4_vs_ckpt={dC4_chk:+.4e}", flush=True)
assert abs(dC4_chk) < 1e-3

du_dE = np.zeros(3); dL_dE = np.zeros(3); dS_dE = np.zeros(3)
dV_dE = np.zeros((3, 3, 3))
for c_idx, cname in [(0, "Ex"), (2, "Ez")]:
    ev_p = np.zeros(3); ev_p[c_idx] = efield_au
    rp, _ = run_x2c_point(qm0, qch, basis, mm0, mq0, efield_au=ev_p, xc=xc,
                          grids_level=grids_level, dm0=dm0, beta=2.5)
    rm, _ = run_x2c_point(qm0, qch, basis, mm0, mq0, efield_au=-ev_p, xc=xc,
                          grids_level=grids_level, dm0=dm0, beta=2.5)
    dE_VA = 2.0 * efield_au * AU_EF_TO_V_A
    du_dE[c_idx] = (rp["C4_mhz_fm2"] - rm["C4_mhz_fm2"]) * DR2_NOMINAL / dE_VA
    dL_dE[c_idx] = (rp["L_mhz_fm2"] - rm["L_mhz_fm2"]) * DR2_NOMINAL / dE_VA
    dS_dE[c_idx] = (rp["S_mhz_fm2"] - rm["S_mhz_fm2"]) * DR2_NOMINAL / dE_VA
    dV_dE[:, :, c_idx] = (np.array(rp["V_tot"]) - np.array(rm["V_tot"])) / dE_VA
    print(f"  [{cname}] t={rp['wall_s']:.1f}+{rm['wall_s']:.1f}s "
          f"du/dE={du_dE[c_idx]:+.2f} MHz/(V/A) (dL={dL_dE[c_idx]:+.2f}, dS={dS_dE[c_idx]:+.2f}) "
          f"max|dV/dE|={np.max(np.abs(dV_dE[:,:,c_idx])):.2f}", flush=True)

_apply_sym_efield(SWAP_XY, du_dE, dL_dE, dS_dE, dV_dE, 0, 1)
payload["du_dE_MHz_per_VA"] = du_dE.tolist()
payload["dL_dE_MHz_per_VA"] = dL_dE.tolist()
payload["dS_dE_MHz_per_VA"] = dS_dE.tolist()
payload["dV_dE_VA2_per_VA"] = dV_dE.tolist()
save_ckpt(path, payload)
print(f"Updated {path} with E-field tensors!", flush=True)
