#!/usr/bin/env python3
"""
Fast supplementary convergence & cosmological-response check for PC-007003:
  1. 3-point mesh-resolution convergence ladder (N=128^3 -> 192^3 -> 256^3)
     for the larger 2D slab geometry R_v2d=18, Delta_chi=50 (using the saved
     N=256^3 fiducial stack in results/extended_n256_validation.json).
  2. Cosmological response ratio DeltaSigma_Alt(R) / DeltaSigma_Fid(R) (PM vs
     zero-free-parameter theory) on the N=256^3 fiducial & shifted-cosmology
     ensembles for 3D unconstrained (1pt+Sph) and 2D slab unconstrained
     (1pt+1LPT, R12_D50 & R18_D50).
  3. Fixed-Delta_2D massive-neutrino sensitivity (M_nu: 0 -> 0.4 eV at fixed A_s)
     of 2D slab 1pt+1LPT.

Saves results/convergence_and_ratio_check.json (~2 min on 1 core).
"""
from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

import numpy as np

ROOT = Path(__file__).resolve().parent
RES = ROOT / "results"
RES.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(ROOT))

import cosmology_pk as cpk
import void_theory as vt
import pm_sim_validate as pm


def main():
    t0 = time.time()
    c_fid = cpk.Cosmology()
    rho = c_fid.rho_m0_msun_h()
    ext = json.load(open(RES / "extended_n256_validation.json"))

    # 1. R18_D50 mesh-resolution convergence ladder (N=128, 192 vs saved N=256)
    rp_e18 = np.linspace(0.0, 54.0, 19)
    rl_e18 = np.linspace(0.0, 72.0, 19)
    sv256 = ext["cosmo_runs"]["fid"]["slabs"]["R18_D50"]
    R_sl18 = np.array(sv256["R_edges_slab"])
    ds_u256 = np.array(sv256["DS_pm_u"])
    ds_g256 = np.array(sv256["DS_pm_g"])
    m_r18 = (R_sl18 >= 12.0) & (R_sl18 <= 45.0)

    r18_ladder = {"R_edges_slab": R_sl18.tolist(), "N256_DS_pm_u": ds_u256.tolist(), "N256_DS_pm_g": ds_g256.tolist()}
    for N in [128, 192]:
        g_sum, g_nv, g_dm = np.zeros((18, 18)), 0, 0.0
        u_sum, u_nv, u_dm = np.zeros((18, 18)), 0, 0.0
        dchi_eff = float("nan")
        for sd in [100, 101]:
            delta, _ = pm.run_pm(c_fid, N=N, L=500.0, z_i=49.0, z_f=0.0, n_steps=25, seed=sd)
            pg, ng, dmg = pm.find_and_stack_slab_voids_2d(delta, 500.0, 18.0, 50.0, -0.30, rp_e18, rl_e18)
            pu, nu, dmu, dchi_eff, _ = pm.find_and_stack_slab_unconstrained_2d(
                delta, 500.0, 18.0, 50.0, -0.30, rp_e18, rl_e18, max_per_slice=1000, seed=77 + sd
            )
            g_sum += pg * ng; g_nv += ng; g_dm += dmg * ng
            u_sum += pu * nu; u_nv += nu; u_dm += dmu * nu
        _, _, _, ds_u = vt.slab_grid_to_deltasigma(u_sum / u_nv, rp_e18, rl_e18, rho)
        _, _, _, ds_g = vt.slab_grid_to_deltasigma(g_sum / g_nv, rp_e18, rl_e18, rho)
        sh_u = (ds_u256 / ds_u - 1.0) * 100.0
        sh_g = (ds_g256 / ds_g - 1.0) * 100.0
        r18_ladder[f"N{N}"] = {
            "N": N, "dx": 500.0 / N, "dchi_eff": float(dchi_eff),
            "u_dm": u_dm / u_nv, "g_dm": g_dm / g_nv,
            "DS_pm_u": ds_u.tolist(), "DS_pm_g": ds_g.tolist(),
            "shift_256_vs_N_u_pct": sh_u.tolist(), "shift_256_vs_N_g_pct": sh_g.tolist(),
            "rms_shift_12_45_u_pct": float(np.sqrt(np.mean(sh_u[m_r18] ** 2))),
            "rms_shift_12_45_g_pct": float(np.sqrt(np.mean(sh_g[m_r18] ** 2))),
        }

    # 2. Cosmological response ratios Alt / Fid on N=256^3 ensembles
    u3f = ext["cosmo_runs"]["fid"]["unconstr_3d"]
    u3a = ext["cosmo_runs"]["alt"]["unconstr_3d"]
    Re = np.array(u3f["R_eval"]) / 18.0
    m15 = Re <= 1.55
    r_pm3 = np.array(u3a["DS_pm"]) / np.array(u3f["DS_pm"])
    r_sph3 = np.array(u3a["DS_1pt_sph"]) / np.array(u3f["DS_1pt_sph"])
    r_zel3 = np.array(u3a["DS_1pt_zel"]) / np.array(u3f["DS_1pt_zel"])
    cosmo_ratios = {
        "unconstr_3d": {
            "R_over_Rv": Re.tolist(),
            "ratio_pm": r_pm3.tolist(), "ratio_1pt_sph": r_sph3.tolist(), "ratio_1pt_zel": r_zel3.tolist(),
            "rms_err_sph_le15_pct": float(np.sqrt(np.mean((r_sph3[m15] / r_pm3[m15] - 1.0) ** 2)) * 100.0),
            "rms_err_sph_le25_pct": float(np.sqrt(np.mean((r_sph3 / r_pm3 - 1.0) ** 2)) * 100.0),
            "rms_err_zel_le15_pct": float(np.sqrt(np.mean((r_zel3[m15] / r_pm3[m15] - 1.0) ** 2)) * 100.0),
        },
        "unconstr_2d_slabs": {},
    }
    for name in ["R12_D50", "R18_D50"]:
        sf = ext["cosmo_runs"]["fid"]["slabs"][name]
        sa = ext["cosmo_runs"]["alt"]["slabs"][name]
        R_sl = np.array(sf["R_edges_slab"])
        lo, hi = sf["eval_mask_R_range"]
        m = (R_sl >= lo) & (R_sl <= hi)
        rp = np.array(sa["DS_pm_u"]) / np.array(sf["DS_pm_u"])
        rt = np.array(sa["DS_1lpt_u"]) / np.array(sf["DS_1lpt_u"])
        rl = np.array(sa["DS_lin_u"]) / np.array(sf["DS_lin_u"])
        cosmo_ratios["unconstr_2d_slabs"][name] = {
            "eval_range": [lo, hi],
            "mean_ratio_pm": float(np.mean(rp[m])), "mean_ratio_1pt_1lpt": float(np.mean(rt[m])),
            "rms_err_1pt_1lpt_pct": float(np.sqrt(np.mean((rt[m] / rp[m] - 1.0) ** 2)) * 100.0),
            "rms_err_lin_1pt_pct": float(np.sqrt(np.mean((rl[m] / rp[m] - 1.0) ** 2)) * 100.0),
        }

    # 3. 2D slab 1pt+1LPT fixed-Delta_2D M_nu sensitivity (0 -> 0.4 eV at fixed A_s)
    c4 = cpk.Cosmology(M_nu=0.4)
    c4._norm = c_fid._norm
    rp_e12 = np.linspace(0.0, 36.0, 19)
    rl_e12 = np.linspace(0.0, 72.0, 19)
    rpm12 = 0.5 * (rp_e12[:-1] + rp_e12[1:])
    rlm12 = 0.5 * (rl_e12[:-1] + rl_e12[1:])
    _, _, ev0 = vt.projected_slab_2d_1lpt_profile_3d(rpm12, rlm12, c_fid, 12.0, -0.4608, 50.78125, add_curvature=False, nk=200, nq=241)
    _, _, ev4 = vt.projected_slab_2d_1lpt_profile_3d(rpm12, rlm12, c4, 12.0, -0.4608, 50.78125, add_curvature=False, nk=200, nq=241)
    R_sl12, _, _, ds0 = vt.slab_grid_to_deltasigma(vt.bin_slab_profile_area(ev0, rp_e12, rl_e12), rp_e12, rl_e12, c_fid.rho_m0_msun_h())
    _, _, _, ds4 = vt.slab_grid_to_deltasigma(vt.bin_slab_profile_area(ev4, rp_e12, rl_e12), rp_e12, rl_e12, c4.rho_m0_msun_h())
    slab_mnu = {
        "R_edges_slab": R_sl12.tolist(),
        "Mnu_04_rel_pct_fixed_Delta2d": ((ds4 / ds0 - 1.0) * 100.0).tolist(),
    }

    out = {"r18_d50_resolution_ladder": r18_ladder, "cosmo_response_ratios_n256": cosmo_ratios, "slab_2d_mnu_fixed_depth": slab_mnu}
    with open(RES / "convergence_and_ratio_check.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved results/convergence_and_ratio_check.json in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
