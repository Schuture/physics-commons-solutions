"""Supplementary error-separation and high-N_MC diagnostics for PC-006999:
  1. Direct 3D PM test of moving-center shift (PM_adv - PM_fix) vs additive d2
     (Massara & Sheth 2018 Eq. 13), multiplicative (1+delta)*d2, and Bernardeau-
     nonlinearized d2 (Massara & Sheth 2018 Eq. 19), with radial-region error
     separation (u in [0,1], [1,2], [2,3]).
  2. Radial-region error separation (u in [0,1], [1,2], [2,3], and u >= 0.3
     excluding the 1D concentric Jensen central bin) of T2 vs T8 across BD16 tests.
  3. Comparison of T2, T7, and T8 against the higher-resolution 192^3 (L=500)
     and larger-volume 192^3 (L=750) PM convergence profiles.
  4. High-N_MC (n_mc=48000, 4x production) T8 MC-noise separation check on the
     four BD16 bins where T2 ties or beats production T8 (dv=-0.6, R=15-19,
     R=24-32, z=2.0).
"""
from __future__ import annotations

import json
import os
import sys
import time
from concurrent.futures import ProcessPoolExecutor
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

from cosmology import FlatLCDM, compute_profile_covariance
from cgmse_theory import (
    _enclosed_to_shell,
    _psd_sqrt,
    _single_stream_map,
    conditional_mean_and_cov,
    predict_eulerian_selected_profile,
    predict_t2_spherical_baseline,
)
from spherical_model import delta_E_to_delta_L_exact, make_shell_grid
from ellipsoidal_cgmse import (
    draw_traceless_shear_eigs,
    evolve_ellipsoidal_batch,
    predict_ellipsoidal_eulerian,
    predict_ellipsoidal_lagrangian,
)

DATA_DIR = os.path.join(SCRIPT_DIR, "data")


def rmse(a, b):
    a = np.asarray(a, dtype=np.float64)
    b = np.asarray(b, dtype=np.float64)
    return float(np.sqrt(np.mean((a - b) ** 2)))


def _rlist(x):
    return [round(float(v), 6) for v in x]


def _run_one_t8_high_nmc(task):
    tag, z, Rv, dv, Rg, bd16, t2_prof, t8_prod_rmse, n_mc = task
    cosmo = FlatLCDM.from_name("planck18")
    t0 = time.time()
    pr = predict_ellipsoidal_eulerian(
        cosmo, z, Rv, dv, R_g=Rg, n_shells=128, n_mc=n_mc, n_steps=50, n_dirs=32, n_rbins=15, seed=7
    )
    dt = time.time() - t0
    bd = np.array(bd16, dtype=np.float64)
    t2 = np.array(t2_prof, dtype=np.float64)
    t8 = pr["delta_t8"]
    return tag, dict(
        z=z, dv=dv, mean_Rv=Rv, n_mc=n_mc, runtime_s=round(dt, 1),
        n_selected=int(pr["n_selected"]), n_unclosed=int(pr["n_unclosed_outer"]),
        ess=round(float(pr["ess_selected"]), 1),
        frac_near_rhi=round(float(pr["frac_near_rhi"]), 4),
        Delta_at_1=round(float(pr["Delta_at_1"]), 4),
        mc_err_max=round(float(np.max(pr["mc_err_t8"])), 5),
        T8_48k=_rlist(t8),
        T8_48k_mc_err=_rlist(pr["mc_err_t8"]),
        rmse_T2=round(rmse(t2, bd), 4),
        rmse_T8_prod=round(float(t8_prod_rmse), 4),
        rmse_T8_48k=round(rmse(t8, bd), 4),
        rmse_T2_u_ge_03=round(rmse(t2[1:], bd[1:]), 4),
        rmse_T8_48k_u_ge_03=round(rmse(t8[1:], bd[1:]), 4),
    )


def _run_one_t7_redshift_8k(task):
    k, rec, Rg, u_edges = task
    cosmo = FlatLCDM.from_name("planck18")
    t0 = time.time()
    t7 = predict_ellipsoidal_lagrangian(
        cosmo, rec["z"], rec["lag_Rv"], rec["dv"], R_g=Rg, n_shells=128, n_mc=8000, n_steps=60,
        n_dirs=32, r_edges_override=u_edges * rec["lag_Rv"], seed=7,
    )
    pm = np.array(rec["pm_adv"], dtype=np.float64)
    t2m = np.array(rec["T2_lag_d2"], dtype=np.float64)
    t7m_2k = np.array(rec["T7_lag_d2"], dtype=np.float64)
    t7m_8k = t7["delta_t7_d2"]
    t7a_8k = t7["delta_t7_add"]
    return k, dict(
        z=rec["z"], dv=rec["dv"], lag_Rv=rec["lag_Rv"], n_mc=8000, runtime_s=round(time.time() - t0, 1),
        mc_err_max=round(float(np.max(t7["mc_err"])), 5),
        rmse_T2_d2=round(rmse(t2m, pm), 4),
        rmse_T7_2k_d2=round(rec["rmse_lag_adv"], 4),
        rmse_T7_8k_d2=round(rmse(t7m_8k, pm), 4),
        rmse_T7_8k_d2_add=round(rmse(t7a_8k, pm), 4),
        T2_d2_regions=dict(interior_0_1=round(rmse(t2m[:5], pm[:5]), 4), wall_1_2=round(rmse(t2m[5:10], pm[5:10]), 4), outer_2_3=round(rmse(t2m[10:], pm[10:]), 4)),
        T7_2k_d2_regions=dict(interior_0_1=round(rmse(t7m_2k[:5], pm[:5]), 4), wall_1_2=round(rmse(t7m_2k[5:10], pm[5:10]), 4), outer_2_3=round(rmse(t7m_2k[10:], pm[10:]), 4)),
        T7_8k_d2_regions=dict(interior_0_1=round(rmse(t7m_8k[:5], pm[:5]), 4), wall_1_2=round(rmse(t7m_8k[5:10], pm[5:10]), 4), outer_2_3=round(rmse(t7m_8k[10:], pm[10:]), 4)),
    )


def _compute_eq20_coupling(cosmo, z, Rv, dv, Rg, u_edges, pm_adv, n_mc=2500, seed=7):
    """Massara & Sheth (2018) Eq. (20): subsume enclosed linear moving-center shift
    D(a) * delta2_enclosed(q) directly inside nonlinear spherical (T2) and ellipsoidal
    multi-shell (T7) gravitational evolution (automatic mass conservation & positivity).
    """
    rng = np.random.default_rng(seed)
    a_end = 1.0 / (1.0 + z)
    D_a = cosmo.growth_D(a_end)
    dL0, R_rat = delta_E_to_delta_L_exact(cosmo, dv, a_end=a_end)
    R_L = Rv / R_rat
    r_edges = u_edges * Rv
    r_vol = (0.5 * (r_edges[:-1] ** 3 + r_edges[1:] ** 3)) ** (1.0 / 3.0)
    q_grid, dm3 = make_shell_grid(5.0 * Rv, 128, spacing="linear")
    q_check = np.geomspace(1.01 * R_L, 5.0 * Rv, 64)
    cov = compute_profile_covariance(
        cosmo, q_grid, R_L=R_L, R_g=Rg, filter_type="tophat",
        k_max=50.0, n_k=8192, q_check=q_check, smooth_mass_shells=True,
    )
    d2_enc_z0_eq = D_a * cov["delta2_enclosed"]
    cond = conditional_mean_and_cov(cov, c_mode="est", delta_v_L_z0=dL0, rng=rng, use_all=True)

    dL_est_eff_z = (cond["mu_mean"][:128] + d2_enc_z0_eq) * D_a
    x_s, dE_s = _single_stream_map(q_grid, dL_est_eff_z, method="exact_lcdm", cosmo=cosmo, a_end=a_end)
    sc_idx = np.where(np.diff(x_s) <= 0)[0]
    cut_s = sc_idx[0] + 1 if sc_idx.size > 0 else len(x_s)
    t2_eq20 = _enclosed_to_shell(r_vol, np.interp(r_vol, x_s[:cut_s], dE_s[:cut_s]))

    L_sig = _psd_sqrt(cond["Sigma"])
    n_tot = cond["Sigma"].shape[0]
    ens = np.empty((n_mc, 128), dtype=np.float64)
    n_acc = 0
    n_tried = 0
    c_s, c_w, A = cond["c_samples"], cond["c_weights"], cond["A"]
    while n_acc < n_mc and n_tried < 20 * n_mc:
        m = min(2048, 20 * n_mc - n_tried)
        ci = rng.choice(c_s.shape[0], size=m, p=c_w)
        dr = c_s[ci] @ A.T + rng.standard_normal((m, n_tot)) @ L_sig.T
        n_tried += m
        ok = np.all(dr[:, 128:] > dL0, axis=1)
        good = dr[ok, :128]
        tk = min(good.shape[0], n_mc - n_acc)
        if tk > 0:
            ens[n_acc : n_acc + tk] = good[:tk]
            n_acc += tk
    s_eig = draw_traceless_shear_eigs(cov["C_qq"], n_acc, rng)
    a_i = min(1e-2, 0.1 * a_end)
    Di, fi = cosmo.growth_D(a_i), cosmo.growth_f(a_i)
    t7_eq20, _, _ = evolve_ellipsoidal_batch(
        q_grid, dm3, ens + d2_enc_z0_eq[None, :], s_eig, cosmo.Omega_m, cosmo.Omega_L,
        Di, fi, np.log(a_i), np.log(a_end), 60, r_edges, 32, False, 0.12, 0.05,
    )
    pm = np.array(pm_adv, dtype=np.float64)

    def _regs(a):
        return dict(
            all=round(rmse(a, pm), 4),
            interior_0_1=round(rmse(a[:5], pm[:5]), 4),
            wall_1_2=round(rmse(a[5:10], pm[5:10]), 4),
            outer_2_3=round(rmse(a[10:], pm[10:]), 4),
        )

    return dict(
        T2_Eq20=_rlist(t2_eq20),
        T7_Eq20=_rlist(t7_eq20),
        T2_Eq20_rmse=_regs(t2_eq20),
        T7_Eq20_rmse=_regs(t7_eq20),
        min_T2_Eq20=round(float(np.min(t2_eq20)), 4),
        min_T7_Eq20=round(float(np.min(t7_eq20)), 4),
    )


def main():
    p = json.load(open(os.path.join(DATA_DIR, "production_benchmarks.json")))
    cp = json.load(open(os.path.join(DATA_DIR, "convergence_pm.json")))
    cosmo = FlatLCDM.from_name("planck18")
    Rg = p["R_g"]
    u_edges = np.array(p["u_edges"], dtype=np.float64)

    out = dict(u_mid=p["u_mid"])

    # 1. Direct PM_adv - PM_fix coupling test & radial error separation (incl. MS18 Eq. 19)
    shift_diag = {}
    for k in ["dv=-0.5", "dv=-0.7"]:
        r = p["ablation_z0"][k]
        pm_f = np.array(r["pm_fix"])
        pm_a = np.array(r["pm_adv"])
        d2 = np.array(r["d2_lag"])
        t7 = np.array(r["T7_ecgmse_lag"])
        t7m = np.array(r["T7_ecgmse_lag_d2"])
        t7a = np.array(r["T7_ecgmse_lag_d2_add"])
        d2_eq19 = (1.0 - d2 / 1.686) ** (-1.686) - 1.0
        t7_eq19 = t7 + d2_eq19
        diff_pm = pm_a - pm_f
        pred_mult = (1.0 + pm_f) * d2

        def reg_rmses(a, b):
            return dict(
                all=round(rmse(a, b), 4),
                interior_0_1=round(rmse(a[:5], b[:5]), 4),
                wall_1_2=round(rmse(a[5:10], b[5:10]), 4),
                outer_2_3=round(rmse(a[10:], b[10:]), 4),
            )

        shift_diag[k] = dict(
            pm_adv_minus_fix=_rlist(diff_pm),
            d2_add=_rlist(d2),
            d2_mult_from_pmfix=_rlist(pred_mult),
            d2_eq19=_rlist(d2_eq19),
            shift_rmse_vs_pm={
                "add_Eq13": reg_rmses(d2, diff_pm),
                "mult": reg_rmses(pred_mult, diff_pm),
                "bern_Eq19": reg_rmses(d2_eq19, diff_pm),
            },
            profile_rmse_vs_pm_adv={
                "T7_no_d2": reg_rmses(t7, pm_a),
                "T7_d2_mult": reg_rmses(t7m, pm_a),
                "T7_d2_add_Eq13": reg_rmses(t7a, pm_a),
                "T7_d2_Eq19": reg_rmses(t7_eq19, pm_a),
            },
            min_T7_d2_Eq19=round(float(np.min(t7_eq19)), 4),
        )
        eq20 = _compute_eq20_coupling(cosmo, 0.0, r["lag_mean_Rv"], r["dv"], Rg, u_edges, pm_a, n_mc=2500, seed=7)
        shift_diag[k]["profile_rmse_vs_pm_adv"]["T7_d2_Eq20"] = eq20["T7_Eq20_rmse"]
        shift_diag[k]["profile_rmse_vs_pm_adv"]["T2_d2_Eq20"] = eq20["T2_Eq20_rmse"]
        shift_diag[k]["min_T7_d2_Eq20"] = eq20["min_T7_Eq20"]
        shift_diag[k]["min_T2_d2_Eq20"] = eq20["min_T2_Eq20"]
        shift_diag[k]["T7_Eq20"] = eq20["T7_Eq20"]
        shift_diag[k]["T2_Eq20"] = eq20["T2_Eq20"]
    out["moving_center_coupling_diagnostic"] = shift_diag

    # 2. Radial-region error separation of T2 vs T8 across BD16 tests
    bd16_sep = {}
    cases = [
        ("dv=-0.4", p["threshold_sweep_z0"]["dv=-0.4"], "T2", "T8", "bd16"),
        ("dv=-0.5", p["threshold_sweep_z0"]["dv=-0.5"], "T2", "T8", "bd16"),
        ("dv=-0.6", p["threshold_sweep_z0"]["dv=-0.6"], "T2", "T8", "bd16"),
        ("dv=-0.7", p["threshold_sweep_z0"]["dv=-0.7"], "T2", "T8", "bd16"),
        ("dv=-0.8", p["threshold_sweep_z0"]["dv=-0.8"], "T2", "T8", "bd16"),
        ("R=12-15", p["radius_sweep_z0_dv05"]["R=12-15"], "T2", "T8", "bd16"),
        ("R=15-19", p["radius_sweep_z0_dv05"]["R=15-19"], "T2", "T8", "bd16"),
        ("R=19-24", p["radius_sweep_z0_dv05"]["R=19-24"], "T2", "T8", "bd16"),
        ("R=24-32", p["radius_sweep_z0_dv05"]["R=24-32"], "T2", "T8", "bd16"),
        ("z=2.0", p["redshift_sweep"]["z=2.0"], "T2_eul", "T8_eul", "bd16"),
    ]
    for tag, rec, t2k, t8k, bdk in cases:
        bd = np.array(rec[bdk])
        t2 = np.array(rec[t2k])
        t8 = np.array(rec[t8k])
        bd16_sep[tag] = dict(
            T2=dict(all=round(rmse(t2, bd), 4), u_ge_03=round(rmse(t2[1:], bd[1:]), 4),
                    interior_0_1=round(rmse(t2[:5], bd[:5]), 4), wall_1_2=round(rmse(t2[5:10], bd[5:10]), 4),
                    outer_2_3=round(rmse(t2[10:], bd[10:]), 4)),
            T8=dict(all=round(rmse(t8, bd), 4), u_ge_03=round(rmse(t8[1:], bd[1:]), 4),
                    interior_0_1=round(rmse(t8[:5], bd[:5]), 4), wall_1_2=round(rmse(t8[5:10], bd[5:10]), 4),
                    outer_2_3=round(rmse(t8[10:], bd[10:]), 4)),
        )
    out["bd16_radial_error_separation"] = bd16_sep

    # 3. T2 vs T7 vs T8 against 192^3 (L=500, dx=2.60) and 192^3 (L=750) PM runs
    ab5 = p["ablation_z0"]["dv=-0.5"]
    pm_res_cmp = {}
    for lbl, row in [
        ("N128_L500_seed42", cp["resolution_L500"][1]),
        ("N192_L500_seed42", cp["resolution_L500"][2]),
        ("N192_L750_seed42", cp["boxsize_matched_dx"][2]),
    ]:
        rv_pm = float(row["mean_Rv"])
        dm_pm = np.array(row["dm"])
        t2c = predict_t2_spherical_baseline(
            cosmo, 0.0, rv_pm, -0.5, R_g=Rg, n_shells=128, r_edges_override=u_edges * rv_pm, smooth_mass_shells=True, seed=7
        )
        pm_res_cmp[lbl] = dict(
            ng=row["ng"], box=row["box"], dx=row["dx"], N_voids=row["N_voids"], mean_Rv=rv_pm,
            rmse_T2=round(rmse(t2c["delta_t2"], dm_pm), 4),
            rmse_T2_exactbin=round(rmse(t2c["delta_t2_exactbin"], dm_pm), 4),
            rmse_T7_ablation=round(rmse(ab5["eul_T7"], dm_pm), 4),
            rmse_T8_ablation=round(rmse(ab5["eul_T8"], dm_pm), 4),
        )
    out["pm_highres_comparison"] = pm_res_cmp

    # 4. High-N_MC (48000) T8 MC-noise separation on the 4 tie/loss bins (2 workers)
    print("Running 4x high-N_MC (n_mc=48000) T8 diagnostic on 4 BD16 tie/loss bins (2 workers)...")
    t8_tasks = [
        ("dv=-0.6", 0.0, p["threshold_sweep_z0"]["dv=-0.6"]["mean_Rv"], -0.6, Rg,
         p["threshold_sweep_z0"]["dv=-0.6"]["bd16"], p["threshold_sweep_z0"]["dv=-0.6"]["T2"],
         p["threshold_sweep_z0"]["dv=-0.6"]["rmse_T8"], 48000),
        ("R=15-19", 0.0, p["radius_sweep_z0_dv05"]["R=15-19"]["mean_Rv"], -0.5, Rg,
         p["radius_sweep_z0_dv05"]["R=15-19"]["bd16"], p["radius_sweep_z0_dv05"]["R=15-19"]["T2"],
         p["radius_sweep_z0_dv05"]["R=15-19"]["rmse_T8"], 48000),
        ("R=24-32", 0.0, p["radius_sweep_z0_dv05"]["R=24-32"]["mean_Rv"], -0.5, Rg,
         p["radius_sweep_z0_dv05"]["R=24-32"]["bd16"], p["radius_sweep_z0_dv05"]["R=24-32"]["T2"],
         p["radius_sweep_z0_dv05"]["R=24-32"]["rmse_T8"], 48000),
        ("z=2.0", 2.0, p["redshift_sweep"]["z=2.0"]["eul_Rv"], -0.4, Rg,
         p["redshift_sweep"]["z=2.0"]["bd16"], p["redshift_sweep"]["z=2.0"]["T2_eul"],
         p["redshift_sweep"]["z=2.0"]["rmse_eul_T8"], 48000),
    ]
    t8_high = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        for tag, res in ex.map(_run_one_t8_high_nmc, t8_tasks):
            t8_high[tag] = res
            print(f"  {tag:8s}: T2={res['rmse_T2']:.4f} | T8(12k)={res['rmse_T8_prod']:.4f} -> T8(48k)={res['rmse_T8_48k']:.4f} (u>=0.3: T2={res['rmse_T2_u_ge_03']:.4f} vs T8_48k={res['rmse_T8_48k_u_ge_03']:.4f}, ESS={res['ess']:.0f}, mc_max={res['mc_err_max']:.4f}, {res['runtime_s']}s)")
    out["t8_high_nmc_48k_diagnostic"] = t8_high

    # 5. High-N_MC (8000) T7 redshift-sweep check (z=0.5, 1.0, 2.0 Lag adv)
    print("Running 4x high-N_MC (n_mc=8000) T7 diagnostic on redshift sweep z=0.5, 1.0, 2.0 (2 workers)...")
    t7_tasks = [(k, p["redshift_sweep"][k], Rg, u_edges) for k in ["z=0.5", "z=1.0", "z=2.0"]]
    t7_high = {}
    with ProcessPoolExecutor(max_workers=2) as ex:
        for k, res in ex.map(_run_one_t7_redshift_8k, t7_tasks):
            t7_high[k] = res
            print(f"  {k}: T2+d2={res['rmse_T2_d2']:.4f} | T7+d2(2k)={res['rmse_T7_2k_d2']:.4f} -> T7+d2(8k)={res['rmse_T7_8k_d2']:.4f} (mc_max={res['mc_err_max']:.5f}, {res['runtime_s']}s)")
    out["t7_redshift_high_nmc_8k_diagnostic"] = t7_high

    # 6. Formal 4-box SEM-weighted chi^2/dof and pure-tophat shell robustness
    def chi2_dof(pred, obs, sem_obs, sem_pred=None):
        pred = np.asarray(pred, dtype=np.float64)
        obs = np.asarray(obs, dtype=np.float64)
        var = np.asarray(sem_obs, dtype=np.float64) ** 2
        if sem_pred is not None:
            var = var + np.asarray(sem_pred, dtype=np.float64) ** 2
        var = np.maximum(var, 1e-12)
        return float(np.mean((pred - obs) ** 2 / var))

    chi2_out = {"ablation_lag_adv": {}, "threshold_bd16": {}, "redshift_lag_adv": {}, "radius_bd16": {}}
    for k, r in p["ablation_z0"].items():
        pm, sem = r["pm_adv"], r["pm_adv_sem"]
        chi2_out["ablation_lag_adv"][k] = {
            "T2": round(chi2_dof(r["T2_ss"], pm, sem), 2),
            "T2_d2_mult": round(chi2_dof(r["T2_ss_d2"], pm, sem), 2),
            "T2_d2_add": round(chi2_dof(r["T2_ss_d2_add"], pm, sem), 2),
            "T7": round(chi2_dof(r["T7_ecgmse_lag"], pm, sem), 2),
            "T7_d2_mult": round(chi2_dof(r["T7_ecgmse_lag_d2"], pm, sem), 2),
            "T7_d2_add": round(chi2_dof(r["T7_ecgmse_lag_d2_add"], pm, sem), 2),
        }
    for k, r in p["threshold_sweep_z0"].items():
        bd, sem, mc = r["bd16"], r["bd16_sem"], r["T8_mc_err"]
        chi2_out["threshold_bd16"][k] = {
            "T2": round(chi2_dof(r["T2"], bd, sem), 2),
            "T7": round(chi2_dof(r["T7"], bd, sem), 2),
            "T8_pm_only": round(chi2_dof(r["T8"], bd, sem), 2),
            "T8_pm_plus_mc": round(chi2_dof(r["T8"], bd, sem, mc), 2),
        }
    for k, r in p["redshift_sweep"].items():
        pm, sem = r["pm_adv"], r["pm_adv_sem"]
        chi2_out["redshift_lag_adv"][k] = {
            "T2_d2_mult": round(chi2_dof(r["T2_lag_d2"], pm, sem), 2),
            "T7_d2_mult": round(chi2_dof(r["T7_lag_d2"], pm, sem), 2),
            "T7_d2_add": round(chi2_dof(r["T7_lag_d2_add"], pm, sem), 2),
        }
    for k, r in p["radius_sweep_z0_dv05"].items():
        bd, sem, mc = r["bd16"], r["bd16_sem"], r["T8_mc_err"]
        chi2_out["radius_bd16"][k] = {
            "T2": round(chi2_dof(r["T2"], bd, sem), 2),
            "T8_pm_only": round(chi2_dof(r["T8"], bd, sem), 2),
            "T8_pm_plus_mc": round(chi2_dof(r["T8"], bd, sem, mc), 2),
        }
    out["chi2_dof_diagnostic"] = chi2_out

    pure_out = {}
    for k in ["dv=-0.5", "dv=-0.7"]:
        r = p["ablation_z0"][k]
        Rv, dv, pm = r["lag_mean_Rv"], r["dv"], r["pm_adv"]
        t2p = predict_t2_spherical_baseline(
            cosmo, 0.0, Rv, dv, R_g=Rg, n_shells=128, r_edges_override=u_edges * Rv, smooth_mass_shells=False, seed=7
        )
        t7p = predict_ellipsoidal_lagrangian(
            cosmo, 0.0, Rv, dv, R_g=Rg, n_shells=128, n_mc=2500, n_steps=60, n_dirs=32,
            r_edges_override=u_edges * Rv, smooth_mass_shells=False, seed=7,
        )
        pure_out[k] = dict(
            T2_pure_vs_fix=round(rmse(t2p["delta_t2"], r["pm_fix"]), 4),
            T7_pure_vs_fix=round(rmse(t7p["delta_t7"], r["pm_fix"]), 4),
            T2_pure_d2_mult=round(rmse(t2p["delta_t2_d2_mult"], pm), 4),
            T2_pure_d2_add=round(rmse(t2p["delta_t2_d2_add"], pm), 4),
            T7_pure_no_d2=round(rmse(t7p["delta_t7"], pm), 4),
            T7_pure_d2_mult=round(rmse(t7p["delta_t7_d2"], pm), 4),
            T7_pure_d2_add=round(rmse(t7p["delta_t7_add"], pm), 4),
            min_T7_pure_d2_add=round(float(np.min(t7p["delta_t7_add"])), 4),
        )
    out["pure_tophat_shell_robustness"] = pure_out

    # 7. T2 -> T6 (spherical Eulerian) -> T8 (ellipsoidal Eulerian) ablation on z=0 BD16
    t6_out = {"threshold_z0": {}, "radius_z0_dv05": {}}
    for k, r in p["threshold_sweep_z0"].items():
        t0 = time.time()
        t6 = predict_eulerian_selected_profile(
            cosmo, 0.0, r["mean_Rv"], r["dv"], R_g=Rg, n_shells=128, n_mc=16000, n_steps=50,
            n_rbins=15, smooth_mass_shells=True, seed=7,
        )
        t6_out["threshold_z0"][k] = dict(
            rmse_T2=r["rmse_T2"], rmse_T6_sph_eul=round(rmse(t6["delta_t6"], r["bd16"]), 4),
            rmse_T7_ell_lag=r["rmse_T7"], rmse_T8_ell_eul=r["rmse_T8"],
            T6_ess=round(t6["ess_selected"], 1), T6_sel=t6["n_selected"], runtime_s=round(time.time() - t0, 2),
        )
    for k, r in p["radius_sweep_z0_dv05"].items():
        t0 = time.time()
        t6 = predict_eulerian_selected_profile(
            cosmo, 0.0, r["mean_Rv"], -0.5, R_g=Rg, n_shells=128, n_mc=16000, n_steps=50,
            n_rbins=15, smooth_mass_shells=True, seed=7,
        )
        t6_out["radius_z0_dv05"][k] = dict(
            rmse_T2=r["rmse_T2"], rmse_T6_sph_eul=round(rmse(t6["delta_t6"], r["bd16"]), 4),
            rmse_T7_ell_lag=r["rmse_T7"], rmse_T8_ell_eul=r["rmse_T8"],
            T6_ess=round(t6["ess_selected"], 1), T6_sel=t6["n_selected"], runtime_s=round(time.time() - t0, 2),
        )
    out["t6_spherical_eulerian_ablation"] = t6_out

    out_path = os.path.join(DATA_DIR, "diagnostics.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
