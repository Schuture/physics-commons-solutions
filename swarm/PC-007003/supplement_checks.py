#!/usr/bin/env python3
"""
Supplemental exact checks for PC-007003:
  1. Compares zero-free-param theory (1pt+Sph, 1pt+Zel, EP+Sph, EP+Zel) against
     unconstrained thresholded 3D regions (delta_18 <= -0.5) and greedy
     non-overlapping spherical voids over 6x N=128^3 L=500 PM boxes (plus 1x N=256^3
     L=500 check for unconstrained 3D resolution sensitivity), recording per-seed SE,
     exact Delta_E(<R_v), and fixed b_v_mc.
  2. Runs a pure linear Gaussian field greedy control for 3D spherical voids.
  3. Audits Point-2 Zel'dovich variants across all 6 cases in results/theory_vs_pm.json:
     simple consistent Zel'dovich inversion (without inner-blend mass conservation),
     root-found delta_vL matching exact Delta_E(<R_v) on the uncompensated inner blend,
     and exact mass-conserving EP+Sph / EP+Zel.
  4. Runs 2D projected-slab resolution convergence (2x N=192^3 L=500 fiducial) and
     out-of-sample shifted-cosmology validation (1x N=256^3 L=500, Om=0.25, sigma8=0.90)
     for both unconstrained (1pt+1LPT) and greedy 2D slab stacks.
  5. Runs 1x N=256^3 L=1000 (dx=3.91 h^-1 Mpc) PM box and n_chi=3200 check, updating
     results/convergence_tables.json and saving results/supplement_selection_and_bias.json.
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

import numpy as np
from scipy.optimize import brentq

PC = Path(__file__).resolve().parent
RES = PC / "results"
RES.mkdir(parents=True, exist_ok=True)
sys.path.insert(0, str(PC))

import cosmology_pk as cpk
import void_theory as vt
import pm_sim_validate as pm
import run_void_lensing_study as rvs


def _rms_frac(a: np.ndarray, b: np.ndarray, mask) -> float:
    return float(np.sqrt(np.mean(((a[mask] - b[mask]) / np.maximum(np.abs(b[mask]), 1e-30)) ** 2)) * 100.0)


def _slab_stats(th: np.ndarray, pm_v: np.ndarray, R_sl: np.ndarray) -> dict:
    m8 = (R_sl >= 8.0) & (R_sl <= 30.0)
    m6 = (R_sl >= 6.0) & (R_sl <= 30.0)
    rel = (th / pm_v - 1.0) * 100.0
    return {
        "rel_pct_all": rel.tolist(),
        "rms_8_30_pct": float(np.sqrt(np.mean(rel[m8] ** 2))),
        "rms_6_30_pct": float(np.sqrt(np.mean(rel[m6] ** 2))),
        "min_8_30_pct": float(np.min(rel[m8])),
        "max_8_30_pct": float(np.max(rel[m8])),
        "rel_at_4_pct": float(rel[np.argmin(np.abs(R_sl - 4.0))]),
        "rel_at_12_pct": float(rel[np.argmin(np.abs(R_sl - 12.0))]),
    }


def main():
    t0 = time.time()
    c_fid = cpk.Cosmology()
    c_alt = cpk.Cosmology(Om=0.25, Ob=0.0493, h=0.6736, ns=0.9649, sigma8=0.90, M_nu=0.0)

    # ---------- 1. 6x N=128^3 L=500: Unconstrained vs Greedy 3D Spherical Voids ----------
    print("1. Running 6x N=128^3 unconstrained vs greedy 3D spherical checks...", flush=True)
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
    dvL_s = vt.invert_delta_E_to_delta_L(mean_d_all, Om0=c_fid.Om, z=0.0, mode="spherical")
    dvL_z = vt.invert_delta_E_to_delta_L(mean_d_all, Om0=c_fid.Om, z=0.0, mode="zeldovich")
    rL = np.geomspace(0.5, 95.0, 180)
    dL_1pt_s = dvL_s * c_fid.xi_cross_W(rL, R_L, 0.0, "tophat") / c_fid.sigma_j_sq(R_L, 0, 0.0, "tophat")
    dL_1pt_z = dvL_z * c_fid.xi_cross_W(rL, R_L, 0.0, "tophat") / c_fid.sigma_j_sq(R_L, 0, 0.0, "tophat")
    dL_ep_s, meta_ep = vt.excursion_peak_langevin_profile(rL, c_fid, R_L, dvL_s, z=0.0, n_traj=50000, n_steps=40, seed=42, preserve_enclosed_mass=True)
    dL_ep_z, _ = vt.excursion_peak_langevin_profile(rL, c_fid, R_L, dvL_z, z=0.0, n_traj=50000, n_steps=40, seed=42, preserve_enclosed_mass=True)

    rE1s, dE1s, DE1s = vt.map_lagrangian_to_eulerian_profile(rL, dL_1pt_s, Om0=c_fid.Om, z=0.0, mode="spherical")
    rE1z, dE1z, DE1z = vt.map_lagrangian_to_eulerian_profile(rL, dL_1pt_z, Om0=c_fid.Om, z=0.0, mode="zeldovich")
    rEes, dEes, DEes = vt.map_lagrangian_to_eulerian_profile(rL, dL_ep_s, Om0=c_fid.Om, z=0.0, mode="spherical")
    rEez, dEez, DEez = vt.map_lagrangian_to_eulerian_profile(rL, dL_ep_z, Om0=c_fid.Om, z=0.0, mode="zeldovich")
    _, _, ds_1pt_all = vt.abel_deltasigma_thin(rE1s, dE1s, R_eval, c_fid.rho_m0_msun_h())
    _, _, ds_1pt_zel_all = vt.abel_deltasigma_thin(rE1z, dE1z, R_eval, c_fid.rho_m0_msun_h())
    _, _, ds_ep_all = vt.abel_deltasigma_thin(rEes, dEes, R_eval, c_fid.rho_m0_msun_h())
    _, _, ds_ep_zel_all = vt.abel_deltasigma_thin(rEez, dEez, R_eval, c_fid.rho_m0_msun_h())
    m_in = R_eval <= 1.55 * 18.0
    print(f"   Unconstr 3D (N=128): 1pt+Sph={_rms_frac(ds_1pt_all, ds_all, m_in):.2f}% | 1pt+Zel={_rms_frac(ds_1pt_zel_all, ds_all, m_in):.2f}% | EP+Sph={_rms_frac(ds_ep_all, ds_all, m_in):.2f}% | EP+Zel={_rms_frac(ds_ep_zel_all, ds_all, m_in):.2f}%")

    # ---------- 2. Pure Linear Gaussian Field Greedy 3D Control ----------
    print("2. Running pure linear Gaussian field greedy 3D control...", flush=True)
    rng_g = np.random.default_rng(314)
    wn = rng_g.standard_normal((128, 128, 128)).astype(np.float32)
    dk = np.fft.rfftn(wn, axes=(0, 1, 2))
    kmag = np.sqrt(kx[:, None, None] ** 2 + ky[None, :, None] ** 2 + kz[None, None, :] ** 2)
    pk0 = np.zeros_like(kmag, dtype=np.float64)
    pos_k = kmag > 0
    pk0[pos_k] = c_fid.pk_lin(kmag[pos_k].astype(np.float64), z=0.0)
    dk *= np.sqrt(pk0 * (128**3) / (500.0**3)).astype(np.float32)
    dk[0, 0, 0] = 0.0
    delta_lin = np.fft.irfftn(dk, s=(128, 128, 128), axes=(0, 1, 2)).astype(np.float32)
    cen_lg, dv_lg = pm.find_spherical_voids_3d(delta_lin, 500.0, R_v=18.0, delta_th=-0.5)
    ss_lg, cc_lg = pm.stack_3d_profile(delta_lin, cen_lg, 500.0, r_edges)
    p_lg = ss_lg / np.maximum(cc_lg, 1)
    dL_bbks_lg, _ = vt.bbks_lagrangian_profile(rm, c_fid, R_L=18.0, delta_v_L=float(np.mean(dv_lg)), z=0.0, window="tophat", add_curvature=True)
    gauss_ctrl = {
        "n_voids": int(len(cen_lg)), "mean_d": float(np.mean(dv_lg)),
        "r_mid": rm.tolist(), "delta_greedy_gauss": p_lg.tolist(), "delta_bbks_tophat": dL_bbks_lg.tolist(),
    }
    print(f"   Gaussian greedy control: n={len(cen_lg)}, mean_d={np.mean(dv_lg):.3f}, d(1.5Rv)={np.interp(27.0, rm, p_lg):+.3f} vs BBKS {np.interp(27.0, rm, dL_bbks_lg):+.3f}")

    # ---------- 3. Point-2 Zel'dovich Audit Across All 6 Cases in theory_vs_pm.json ----------
    print("3. Auditing Point-2 Zel'dovich inversion variants across all 6 cases...", flush=True)
    tvp = json.load(open(RES / "theory_vs_pm.json"))
    p2_audit = {}
    for key, v in tvp.items():
        cos = c_fid if v["cosmo"] == "fid" else c_alt
        Rv = v["Rv"]; dth = v["mean_d_found"]
        R_ev = np.array(v["R_eval"]); ds_pm = np.array(v["DS_pm"])
        mi = R_ev <= 1.55 * Rv
        R_L_k = Rv * ((1.0 + dth) ** (1.0 / 3.0))
        d_vL_zel = vt.invert_delta_E_to_delta_L(dth, Om0=cos.Om, z=0.0, mode="zeldovich")
        rL_k = np.geomspace(max(0.05 * R_L_k, 0.3), max(5.5 * R_L_k, 80.0), 180)

        # (a) Simple consistent Zel'dovich inversion WITHOUT inner mass conservation
        (rEz_si, dEz_si_2v, dEz_si_1v, _), _, mt_si = rvs.predict_3d_void_profile(
            cos, Rv, dth, z=0.0, n_traj=50000, n_steps=40, mode="zeldovich", include_2void=True, preserve_enclosed_mass=False
        )
        _, _, ds_si_2v = vt.abel_deltasigma_thin(rEz_si, dEz_si_2v, R_ev, cos.rho_m0_msun_h())
        _, _, ds_si_1v = vt.abel_deltasigma_thin(rEz_si, dEz_si_1v, R_ev, cos.rho_m0_msun_h())

        # (b) Root-found delta_vL on preserve_enclosed_mass=False so Delta_E(<R_v) == dth exactly
        def _de_uncomp(dv_try):
            dL_t, _ = vt.excursion_peak_langevin_profile(rL_k, cos, R_L_k, dv_try, z=0.0, n_traj=50000, n_steps=40, seed=42, preserve_enclosed_mass=False)
            rE_t, _, DE_t = vt.map_lagrangian_to_eulerian_profile(rL_k, dL_t, Om0=cos.Om, z=0.0, mode="zeldovich")
            return float(np.interp(Rv, rE_t, DE_t))
        dv_bq = float(brentq(lambda dv: _de_uncomp(dv) - dth, d_vL_zel * 1.3, d_vL_zel * 0.7, xtol=1e-4))
        dL_bq, mt_bq = vt.excursion_peak_langevin_profile(rL_k, cos, R_L_k, dv_bq, z=0.0, n_traj=50000, n_steps=40, seed=42, preserve_enclosed_mass=False)
        rE_bq, dE_bq_1v, DE_bq = vt.map_lagrangian_to_eulerian_profile(rL_k, dL_bq, Om0=cos.Om, z=0.0, mode="zeldovich")
        ex_wb = 0.5 * (1.0 + np.tanh((rE_bq / Rv - 2.0) / 0.3))
        dE_bq_2v = dE_bq_1v + ex_wb * (mt_bq["b_v_pbs"] * cos.xi_mm_lin(rE_bq, z=0.0))
        _, _, ds_bq_2v = vt.abel_deltasigma_thin(rE_bq, dE_bq_2v, R_ev, cos.rho_m0_msun_h())
        _, _, ds_bq_1v = vt.abel_deltasigma_thin(rE_bq, dE_bq_1v, R_ev, cos.rho_m0_msun_h())

        p2_audit[key] = {
            "mean_d_found": dth,
            "simple_inv_no_mc": {
                "Delta_E_at_Rv": mt_si["Delta_E_at_Rv"],
                "rms_2v_pct": _rms_frac(ds_si_2v, ds_pm, mi), "rms_1v_pct": _rms_frac(ds_si_1v, ds_pm, mi),
            },
            "brentq_no_mc": {
                "dv_root": dv_bq, "Delta_E_at_Rv": float(np.interp(Rv, rE_bq, DE_bq)),
                "rms_2v_pct": _rms_frac(ds_bq_2v, ds_pm, mi), "rms_1v_pct": _rms_frac(ds_bq_1v, ds_pm, mi),
            },
            "exact_mc_sph": {"Delta_E_at_Rv": v["Delta_E_at_Rv_sph"], "rms_2v_pct": v["rms_pct_ep_sph_2v"], "rms_1v_pct": v["rms_pct_ep_sph_1v"]},
            "exact_mc_zel": {"Delta_E_at_Rv": v["Delta_E_at_Rv_zel"], "rms_2v_pct": v["rms_pct_ep_zel_2v"], "rms_1v_pct": v["rms_pct_ep_zel_1v"]},
        }
        print(f"   {key:15s}: simpleInv={p2_audit[key]['simple_inv_no_mc']['rms_2v_pct']:.2f}% (DE={mt_si['Delta_E_at_Rv']:.4f}) | brentqOrig={p2_audit[key]['brentq_no_mc']['rms_2v_pct']:.2f}% | exactZel={v['rms_pct_ep_zel_2v']:.2f}% | exactSph={v['rms_pct_ep_sph_2v']:.2f}%")

    # ---------- 4. 2D Slab Resolution Ladder (N=192^3) & Out-of-Sample Alt Cosmo (N=256^3) + Unconstr 3D N=256^3 ----------
    print("4. Running 2x N=192^3 fiducial + 1x N=256^3 alt-cosmo 2D slab checks + 1x N=256^3 fid 3D unconstr...", flush=True)
    rp_e = np.linspace(0.0, 36.0, 19)
    rl_e = np.linspace(0.0, 72.0, 19)
    rp_m = 0.5 * (rp_e[:-1] + rp_e[1:])
    rl_m = 0.5 * (rl_e[:-1] + rl_e[1:])

    def _run_slab_ensemble(cosmo, N, L, seeds):
        g_sum, g_nv, g_dm = np.zeros((18, 18)), 0, []
        u_sum, u_nv, u_dm = np.zeros((18, 18)), 0, []
        dchi_eff = float("nan")
        for sd in seeds:
            delta, _ = pm.run_pm(cosmo, N=N, L=L, z_i=49.0, z_f=0.0, n_steps=25, seed=sd)
            pg, ng, dmg = pm.find_and_stack_slab_voids_2d(delta, L, 12.0, 50.0, -0.35, rp_e, rl_e)
            pu, nu, dmu, dchi_eff, _ = pm.find_and_stack_slab_unconstrained_2d(delta, L, 12.0, 50.0, -0.35, rp_e, rl_e, max_per_slice=400, seed=77 + sd)
            g_sum += pg * ng; g_nv += ng; g_dm.append(dmg * ng)
            u_sum += pu * nu; u_nv += nu; u_dm.append(dmu * nu)
        pg_m = g_sum / g_nv; dmg_m = float(np.sum(g_dm) / g_nv)
        pu_m = u_sum / u_nv; dmu_m = float(np.sum(u_dm) / u_nv)
        _, mt_u, ev_u = vt.projected_slab_2d_1lpt_profile_3d(rp_m, rl_m, cosmo, 12.0, dmu_m, dchi_eff, z=0.0, add_curvature=False, nk=200, nq=241)
        _, mt_g, ev_g = vt.projected_slab_2d_1lpt_profile_3d(rp_m, rl_m, cosmo, 12.0, dmg_m, dchi_eff, z=0.0, add_curvature=True, nk=200, nq=241)
        g_u_th = vt.bin_slab_profile_area(ev_u, rp_e, rl_e)
        g_g_th = vt.bin_slab_profile_area(ev_g, rp_e, rl_e)
        g_g_lin = vt.bin_slab_profile_area(
            lambda rpa, rla: vt.projected_slab_2d_profile_3d(rpa[:, None], rla[None, :], cosmo, 12.0, dmg_m, dchi_eff, z=0.0, nk_perp=240, nk_par=240, add_curvature=True)[0],
            rp_e, rl_e,
        )
        R_sl, _, _, ds_pm_u = vt.slab_grid_to_deltasigma(pu_m, rp_e, rl_e, cosmo.rho_m0_msun_h())
        _, _, _, ds_th_u = vt.slab_grid_to_deltasigma(g_u_th, rp_e, rl_e, cosmo.rho_m0_msun_h())
        _, _, _, ds_pm_g = vt.slab_grid_to_deltasigma(pg_m, rp_e, rl_e, cosmo.rho_m0_msun_h())
        _, _, _, ds_th_g = vt.slab_grid_to_deltasigma(g_g_th, rp_e, rl_e, cosmo.rho_m0_msun_h())
        _, _, _, ds_lin_g = vt.slab_grid_to_deltasigma(g_g_lin, rp_e, rl_e, cosmo.rho_m0_msun_h())
        return {
            "N": N, "L": L, "dx": L / N, "seeds": seeds, "Delta_chi_eff": dchi_eff,
            "n_voids_g": g_nv, "mean_d2d_g": dmg_m, "n_voids_u": u_nv, "mean_d2d_u": dmu_m,
            "R_edges_slab": R_sl.tolist(),
            "DS_pm_u": ds_pm_u.tolist(), "DS_1lpt_u": ds_th_u.tolist(),
            "DS_pm_g": ds_pm_g.tolist(), "DS_1lpt_g": ds_th_g.tolist(), "DS_lin_g": ds_lin_g.tolist(),
            "err_u_1lpt": _slab_stats(ds_th_u, ds_pm_u, R_sl),
            "err_g_1lpt": _slab_stats(ds_th_g, ds_pm_g, R_sl),
            "err_g_lin": _slab_stats(ds_lin_g, ds_pm_g, R_sl),
            "meta_u_1lpt": mt_u,
        }

    slab_n192_fid = _run_slab_ensemble(c_fid, 192, 500.0, [100, 101])
    slab_n256_alt = _run_slab_ensemble(c_alt, 256, 500.0, [200])
    print(f"   N=192 fid slab: unconstr 1pt+1LPT RMS(8..30)={slab_n192_fid['err_u_1lpt']['rms_8_30_pct']:.2f}% | greedy 1LPT={slab_n192_fid['err_g_1lpt']['rms_8_30_pct']:.1f}%, LinPk={slab_n192_fid['err_g_lin']['rms_8_30_pct']:.1f}%")
    print(f"   N=256 alt slab: unconstr 1pt+1LPT RMS(8..30)={slab_n256_alt['err_u_1lpt']['rms_8_30_pct']:.2f}% | greedy 1LPT={slab_n256_alt['err_g_1lpt']['rms_8_30_pct']:.1f}%, LinPk={slab_n256_alt['err_g_lin']['rms_8_30_pct']:.1f}%")

    # Also check 3D unconstrained regions on 1x N=256^3 L=500 fiducial (seed 100) to verify mesh convergence of 1pt+Sph!
    d256_f, _ = pm.run_pm(c_fid, N=256, L=500.0, z_i=49.0, z_f=0.0, n_steps=25, seed=100)
    dx256 = 500.0 / 256
    kx2, ky2, kz2 = pm.k_grid(256, 500.0)
    kr2 = np.sqrt(kx2[:, None, None] ** 2 + ky2[None, :, None] ** 2 + kz2[None, None, :] ** 2) * 18.0
    W256 = np.ones_like(kr2); m2 = kr2 > 1e-3; W256[m2] = 3.0 * (np.sin(kr2[m2]) - kr2[m2] * np.cos(kr2[m2])) / (kr2[m2] ** 3)
    d_sm256 = np.fft.irfftn(np.fft.rfftn(d256_f, axes=(0, 1, 2)) * W256, s=(256, 256, 256), axes=(0, 1, 2))
    cand256 = np.argwhere(d_sm256 <= -0.5)
    pick256 = np.random.default_rng(123).choice(len(cand256), size=min(2000, len(cand256)), replace=False)
    c_u256 = (cand256[pick256] + 0.5) * dx256
    mean_d_u256 = float(np.mean(d_sm256[cand256[pick256, 0], cand256[pick256, 1], cand256[pick256, 2]]))
    sa256, ca256 = pm.stack_3d_profile(d256_f, c_u256, 500.0, r_edges)
    p_u256 = sa256 / np.maximum(ca256, 1)
    _, _, ds_u256 = vt.abel_deltasigma_thin(rm, p_u256, R_eval, c_fid.rho_m0_msun_h())
    R_L_u256 = 18.0 * ((1.0 + mean_d_u256) ** (1.0 / 3.0))
    dvL_u256 = vt.invert_delta_E_to_delta_L(mean_d_u256, Om0=c_fid.Om, z=0.0, mode="spherical")
    dL_1pt_u256 = dvL_u256 * c_fid.xi_cross_W(rL, R_L_u256, 0.0, "tophat") / c_fid.sigma_j_sq(R_L_u256, 0, 0.0, "tophat")
    rE_u256, dE_u256, _ = vt.map_lagrangian_to_eulerian_profile(rL, dL_1pt_u256, Om0=c_fid.Om, z=0.0, mode="spherical")
    _, _, ds_1pt_u256 = vt.abel_deltasigma_thin(rE_u256, dE_u256, R_eval, c_fid.rho_m0_msun_h())
    unconstr_3d_n256 = {
        "mean_d_u256": mean_d_u256, "DS_all_pm_256": ds_u256.tolist(), "DS_1pt_sph_256": ds_1pt_u256.tolist(),
        "rms_le15Rv_pct": _rms_frac(ds_1pt_u256, ds_u256, m_in),
        "rms_le25Rv_pct": _rms_frac(ds_1pt_u256, ds_u256, slice(None)),
        "DS18_shift_256_vs_128_pct": float((ds_u256[3] / ds_all[3] - 1.0) * 100.0),
    }
    print(f"   Unconstr 3D N=256^3: mean_d={mean_d_u256:.4f}, 1pt+Sph RMS(<=1.5Rv)={unconstr_3d_n256['rms_le15Rv_pct']:.2f}% (<=2.5Rv={unconstr_3d_n256['rms_le25Rv_pct']:.2f}%), DS18 shift 256/128={unconstr_3d_n256['DS18_shift_256_vs_128_pct']:+.2f}%")

    # ---------- 5. N=256^3 L=1000 & n_chi=3200 Convergence Updates ----------
    print("5. Running 1x N=256^3 L=1000 and n_chi=3200 convergence checks...", flush=True)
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
        "unconstrained_Delta_E_at_Rv": {
            "1pt_sph": float(np.interp(18.0, rE1s, DE1s)),
            "1pt_zel": float(np.interp(18.0, rE1z, DE1z)),
            "ep_sph": float(np.interp(18.0, rEes, DEes)),
            "ep_zel": float(np.interp(18.0, rEez, DEez)),
        },
        "unconstrained_rms_le15Rv_pct": {
            "1pt_sph": _rms_frac(ds_1pt_all, ds_all, m_in),
            "1pt_zel": _rms_frac(ds_1pt_zel_all, ds_all, m_in),
            "ep_sph": _rms_frac(ds_ep_all, ds_all, m_in),
            "ep_zel": _rms_frac(ds_ep_zel_all, ds_all, m_in),
        },
        "unconstrained_rms_le25Rv_pct": {
            "1pt_sph": _rms_frac(ds_1pt_all, ds_all, slice(None)),
            "1pt_zel": _rms_frac(ds_1pt_zel_all, ds_all, slice(None)),
            "ep_sph": _rms_frac(ds_ep_all, ds_all, slice(None)),
            "ep_zel": _rms_frac(ds_ep_zel_all, ds_all, slice(None)),
        },
        "unconstrained_3d_n256": unconstr_3d_n256,
        "linear_gaussian_greedy_control": gauss_ctrl,
        "point2_zel_audit": p2_audit,
        "slab_n192_fid": slab_n192_fid,
        "slab_n256_alt": slab_n256_alt,
        "r_mid": rm.tolist(), "delta_all_pm": p_all.tolist(), "delta_greedy_pm": p_grd.tolist(),
        "DS_all_pm": ds_all.tolist(), "DS_greedy_pm": ds_grd.tolist(),
        "DS_1pt_all": ds_1pt_all.tolist(), "DS_1pt_zel_all": ds_1pt_zel_all.tolist(),
        "DS_ep_all": ds_ep_all.tolist(), "DS_ep_zel_all": ds_ep_zel_all.tolist(), "R_eval": R_eval.tolist(),
        "mass_comp_int_1pt": float(np.trapezoid((rE1s**2) * dE1s, rE1s)),
        "mass_comp_int_ep": float(np.trapezoid((rEes**2) * dEes, rEes)),
    }
    with open(RES / "supplement_selection_and_bias.json", "w") as f:
        json.dump(supp, f, indent=2)
    print(f"Supplement complete in {time.time()-t0:.1f}s.")


if __name__ == "__main__":
    main()
