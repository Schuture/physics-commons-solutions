#!/usr/bin/env python3
"""
Supplemental exact checks for PC-007003 (standalone version in submission/PC-007003/):
  1. Recomputes exact 2D slab axis ratios (monotonic np.interp) and updates
     results/slab_2d_elongation.json + figures/fig2_thinlens_and_2d_elongation.png.
  2. Compares zero-free-param theory (1pt+Sph, EP+Sph) against both unconstrained
     thresholded regions (delta_18 <= -0.5) and greedy non-overlapping spherical
     voids over 6x N=128^3 L=500 PM boxes, recording per-seed SE and fixed b_v_mc.
  3. Runs 1x N=256^3 L=1000 (dx=3.91 h^-1 Mpc) PM box and n_chi=3200 check,
     updating results/convergence_tables.json and saving
     results/supplement_selection_and_bias.json.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
os.environ["NUMBA_NUM_THREADS"] = "1"

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

PC = Path(__file__).resolve().parent
RES = PC / "results"
FIG = PC / "figures"
sys.path.insert(0, str(PC))

import cosmology_pk as cpk
import void_theory as vt
import pm_sim_validate as pm


def main():
    t0 = time.time()
    c_fid = cpk.Cosmology()

    s = json.load(open(RES / "slab_2d_elongation.json"))
    rp_m = np.array(s["pm"]["rp_mid"])
    rl_m = np.array(s["pm"]["rl_mid"])
    d_pm23 = np.array(s["pm"]["delta_2d3d_pm"])
    d_th23 = np.array(s["d_th23"])

    def true_ar(arr):
        half = 0.5 * float(arr[0, 0])
        rl_h = float(np.interp(half, arr[0, :], rl_m))
        rp_h = float(np.interp(half, arr[:, 0], rp_m))
        return rl_h / max(rp_h, 1e-6), rl_h, rp_h

    ar_pm, rl_pm, rp_pm = true_ar(d_pm23)
    ar_th, rl_th, rp_th = true_ar(d_th23)
    s.update({
        "axis_ratio_pm": ar_pm, "rl_half_pm": rl_pm, "rp_half_pm": rp_pm,
        "axis_ratio_th": ar_th, "rl_half_th": rl_th, "rp_half_th": rp_th,
    })
    ds_sl = np.array(s["DS_slab_exact"])
    ds_is = np.array(s["DS_iso_same_transverse"])
    s["slab_over_iso_profile"] = (ds_sl / np.where(np.abs(ds_is) > 1e-30, ds_is, 1e-30)).tolist()
    with open(RES / "slab_2d_elongation.json", "w") as f:
        json.dump(s, f)

    tb = json.load(open(RES / "thin_lens_benchmark.json"))
    fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6))
    for zs, col in [(0.5, "#d62728"), (0.8, "#ff7f0e"), (1.5, "#1f77b4")]:
        sub = [b for b in tb if b["z_s"] == zs]
        axes[0].plot([b["Rv"] for b in sub], [b["max_abs_rel_pct"] for b in sub], "o-", color=col, lw=1.8, label=rf"$z_l=0.48, z_s={zs:.2f}$")
    axes[0].axhline(5.0, color="k", ls="--", lw=1.1, label="5% threshold (2311.14586)")
    axes[0].set_yscale("log"); axes[0].set_xlabel(r"$R_v\,[h^{-1}\mathrm{Mpc}]$"); axes[0].set_ylabel(r"$\max|\Sigma_c \gamma_t / \Delta\Sigma_{\rm thin} - 1|$ [%]")
    axes[0].set_title("Beyond-Thin-Lens Breakdown (OCVF App. A)"); axes[0].legend(fontsize=7.5); axes[0].grid(True, alpha=0.25)

    axes[1].plot(rl_m, d_pm23[0, :], "o-", color="#d62728", ms=4, lw=1.7, label=rf"PM $r_\parallel$ ($r_\perp\approx 1$)")
    axes[1].plot(rl_m, d_th23[0, :], "--", color="#d62728", lw=1.6, label=rf"Theory $r_\parallel$ (AR={ar_th:.2f})")
    axes[1].plot(rp_m, d_pm23[:, 0], "s-", color="#1f77b4", ms=4, lw=1.7, label=rf"PM $r_\perp$ ($r_\parallel\approx 2$)")
    axes[1].plot(rp_m, d_th23[:, 0], "--", color="#1f77b4", lw=1.6, label=rf"Theory $r_\perp$ (PM AR={ar_pm:.2f})")
    axes[1].axhline(0.0, color="k", lw=0.7, ls=":")
    axes[1].set_xlim(0, 60); axes[1].set_xlabel(r"Separation $[h^{-1}\mathrm{Mpc}]$"); axes[1].set_ylabel(r"$\delta_{\rm vm}^{(2D)}(r_\perp, r_\parallel)$")
    axes[1].set_title(r"2D Slab Void LOS Elongation ($\Delta\chi=50, R_{v,\rm 2D}=12$)")
    axes[1].legend(fontsize=7.5); axes[1].grid(True, alpha=0.25)
    fig.tight_layout()
    fig.savefig(FIG / "fig2_thinlens_and_2d_elongation.png", dpi=180)
    plt.close(fig)

    r_edges = np.linspace(0.0, 56.0, 29)
    rm = 0.5 * (r_edges[:-1] + r_edges[1:])
    R_eval = np.array([0.4, 0.6, 0.8, 1.0, 1.2, 1.5, 2.0, 2.5]) * 18.0
    dx = 500.0 / 128
    kx, ky, kz = pm.k_grid(128, 500.0)
    kr = np.sqrt(kx[:, None, None] ** 2 + ky[None, :, None] ** 2 + kz[None, None, :] ** 2) * 18.0
    W = np.ones_like(kr); m = kr > 1e-3; W[m] = 3.0 * (np.sin(kr[m]) - kr[m] * np.cos(kr[m])) / (kr[m] ** 3)
    rng = np.random.default_rng(123)

    ds18_seeds = []
    sum_all, cnt_all, d_all = np.zeros(len(rm)), np.zeros(len(rm), dtype=np.int64), []
    sum_grd, cnt_grd = np.zeros(len(rm)), np.zeros(len(rm), dtype=np.int64)
    for sd in [42, 43, 44, 45, 46, 47]:
        delta, _ = pm.run_pm(c_fid, N=128, L=500.0, z_i=49.0, z_f=0.0, n_steps=25, seed=sd)
        cen, _ = pm.find_spherical_voids_3d(delta, 500.0, R_v=18.0, delta_th=-0.5)
        ss, cc = pm.stack_3d_profile(delta, cen, 500.0, r_edges)
        _, _, ds_s = vt.abel_deltasigma_thin(rm, ss / cc, R_eval, c_fid.rho_m0_msun_h())
        ds18_seeds.append(float(ds_s[3]))
        sum_grd += ss; cnt_grd += cc

        d_sm = np.fft.irfftn(np.fft.rfftn(delta, axes=(0, 1, 2)) * W, s=(128, 128, 128), axes=(0, 1, 2))
        cand = np.argwhere(d_sm <= -0.5)
        pick = rng.choice(len(cand), size=min(1000, len(cand)), replace=False)
        c_all = (cand[pick] + 0.5) * dx
        d_all.append(float(np.mean(d_sm[cand[pick, 0], cand[pick, 1], cand[pick, 2]])))
        sa, ca = pm.stack_3d_profile(delta, c_all, 500.0, r_edges)
        sum_all += sa; cnt_all += ca

    p_grd, p_all = sum_grd / cnt_grd, sum_all / cnt_all
    _, _, ds_grd = vt.abel_deltasigma_thin(rm, p_grd, R_eval, c_fid.rho_m0_msun_h())
    _, _, ds_all = vt.abel_deltasigma_thin(rm, p_all, R_eval, c_fid.rho_m0_msun_h())
    ds18_mean = float(np.mean(ds18_seeds))
    ds18_se = float(np.std(ds18_seeds, ddof=1) / math.sqrt(len(ds18_seeds)))

    mean_d_all = float(np.mean(d_all))
    R_L = 18.0 * ((1.0 + mean_d_all) ** (1.0 / 3.0))
    dvL = vt.invert_delta_E_to_delta_L(mean_d_all, Om0=c_fid.Om, z=0.0)
    rL = np.geomspace(0.5, 95.0, 180)
    dL_1pt = dvL * c_fid.xi_cross_W(rL, R_L, 0.0, "tophat") / c_fid.sigma_j_sq(R_L, 0, 0.0, "tophat")
    dL_ep, meta_ep = vt.excursion_peak_langevin_profile(rL, c_fid, R_L, dvL, z=0.0, n_traj=50000, n_steps=40, seed=42)
    rE1, dE1, _ = vt.map_lagrangian_to_eulerian_profile(rL, dL_1pt, Om0=c_fid.Om, z=0.0, mode="spherical")
    rEe, dEe, _ = vt.map_lagrangian_to_eulerian_profile(rL, dL_ep, Om0=c_fid.Om, z=0.0, mode="spherical")
    _, _, ds_1pt_all = vt.abel_deltasigma_thin(rE1, dE1, R_eval, c_fid.rho_m0_msun_h())
    _, _, ds_ep_all = vt.abel_deltasigma_thin(rEe, dEe, R_eval, c_fid.rho_m0_msun_h())
    m_in = R_eval <= 1.55 * 18.0
    rms = lambda a, b, mask: float(np.sqrt(np.mean(((a[mask] - b[mask]) / np.abs(b[mask])) ** 2)) * 100.0)

    d256, _ = pm.run_pm(c_fid, N=256, L=1000.0, z_i=49.0, z_f=0.0, n_steps=25, seed=101)
    cen256, _ = pm.find_spherical_voids_3d(d256, 1000.0, R_v=18.0, delta_th=-0.5)
    ss256, cc256 = pm.stack_3d_profile(d256, cen256, 1000.0, r_edges)
    p256 = ss256 / cc256
    _, _, ds256 = vt.abel_deltasigma_thin(rm, p256, R_eval, c_fid.rho_m0_msun_h())

    ct = json.load(open(RES / "convergence_tables.json"))
    ct["pm"][0]["DS_18_se"] = ds18_se
    ct["pm"][0]["DS_18_seeds"] = ds18_seeds
    ct["pm"] = [x for x in ct["pm"] if x["label"] != "N256_L1000_st25_s1"] + [{
        "label": "N256_L1000_st25_s1", "N": 256, "L": 1000.0, "steps": 25, "n_seeds": 1,
        "DS_18": float(ds256[3]), "n_voids_18": int(len(cen256)), "d_min_18": float(p256[0]),
    }]
    _, _, _, ds3200 = vt.beyond_thin_lens_gamma_t(
        np.array([50.0]), lambda rp, rl: vt.ocvf_tanh_profile(np.sqrt(rp**2 + rl**2), 50.0, 0.25, -0.9), c_fid, 0.48, 0.50, L_los=350.0, n_chi=3200
    )
    ct["n_chi"] = [x for x in ct["n_chi"] if x["n_chi"] != 3200] + [{"n_chi": 3200, "DS_exact_50": float(ds3200[0])}]
    with open(RES / "convergence_tables.json", "w") as f:
        json.dump(ct, f, indent=2)

    supp = {
        "b_v_mc_fixed": meta_ep["b_v_mc"], "b_v_pbs": meta_ep["b_v_pbs"], "mean_d_all": mean_d_all,
        "n128_L500_DS18_mean": ds18_mean, "n128_L500_DS18_se": ds18_se, "n128_L500_DS18_seeds": ds18_seeds,
        "unconstrained_rms_le15Rv_pct": {"1pt_sph": rms(ds_1pt_all, ds_all, m_in), "ep_sph": rms(ds_ep_all, ds_all, m_in)},
        "unconstrained_rms_le25Rv_pct": {"1pt_sph": rms(ds_1pt_all, ds_all, slice(None)), "ep_sph": rms(ds_ep_all, ds_all, slice(None))},
        "r_mid": rm.tolist(), "delta_all_pm": p_all.tolist(), "delta_greedy_pm": p_grd.tolist(),
        "DS_all_pm": ds_all.tolist(), "DS_greedy_pm": ds_grd.tolist(),
        "DS_1pt_all": ds_1pt_all.tolist(), "DS_ep_all": ds_ep_all.tolist(), "R_eval": R_eval.tolist(),
        "mass_comp_int_1pt": float(np.trapezoid((rE1**2) * dE1, rE1)),
        "mass_comp_int_ep": float(np.trapezoid((rEe**2) * dEe, rEe)),
    }
    with open(RES / "supplement_selection_and_bias.json", "w") as f:
        json.dump(supp, f, indent=2)
    print(f"Supplement complete in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
