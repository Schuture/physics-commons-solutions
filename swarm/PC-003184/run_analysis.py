#!/usr/bin/env python3
"""
Full production analysis, Monte Carlo error propagation, validation suite,
convergence tables, template grids, and publication-grade figures for PC-003184:
  Gravitational-wave spectrum of a scaling Abelian-Higgs cosmic string network
  with particle losses.

Strictly single-core (set OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1).
"""

from __future__ import annotations

import csv
import json
import math
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from cosmology import (
    Cosmology,
    HBAR_GEV_S,
    H_LITTLE,
    M_PLANCK_GEV,
    M_PLANCK_RED_GEV,
    lisa_pls_curve,
)
from gw_spectrum import (
    ShrinkageLaw,
    analytic_cutoff_freq,
    analytic_rd_plateau_sigma0,
    omega_gw_h2,
)

# Matplotlib polish
plt.rcParams.update({
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11.5,
    "legend.fontsize": 8.5,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "figure.dpi": 160,
    "savefig.bbox": "tight",
    "lines.linewidth": 1.8,
})


def quantiles_dict(arr: np.ndarray, axis: int = 0) -> dict:
    qs = np.percentile(arr, [2.5, 5.0, 16.0, 50.0, 84.0, 95.0, 97.5], axis=axis)
    return {
        "q025": qs[0].tolist(),
        "q05": qs[1].tolist(),
        "q16": qs[2].tolist(),
        "q50": qs[3].tolist(),
        "q84": qs[4].tolist(),
        "q95": qs[5].tolist(),
        "q975": qs[6].tolist(),
    }


def main() -> None:
    t_start = time.time()
    data_dir = ROOT / "data"
    fig_dir = ROOT / "figures"
    data_dir.mkdir(parents=True, exist_ok=True)
    fig_dir.mkdir(parents=True, exist_ok=True)

    lat = json.loads((data_dir / "lattice_fits.json").read_text())
    cosmo = Cosmology(use_sm_dof=True)
    cosmo_c = Cosmology(use_sm_dof=False)

    # Canonical lattice parameters from arXiv:2408.02364v2 and arXiv:2103.16248
    p_gw_net_mean, p_gw_net_se = 54.0, 16.0
    p_gw_art_mean, p_gw_art_se = 24.2, 1.4
    Gamma_net_mean = 8.0 * p_gw_net_mean / math.pi   # 137.51
    Gamma_net_se = 8.0 * p_gw_net_se / math.pi       # 40.74
    Gamma_art_mean = 8.0 * p_gw_art_mean / math.pi   # 61.62
    Gamma_art_se = 8.0 * p_gw_art_se / math.pi       # 3.57
    Gamma_ng = 50.0

    c1_mean = lat["network_fits"]["linear_L"]["beta"][1]
    c1_se = lat["network_fits"]["linear_L"]["se_ols"][1]
    d1_mean = lat["network_fits"]["linear_E"]["beta"][1]
    d1_se = lat["network_fits"]["linear_E"]["se_ols"][1]
    kp_L_mean = 1.0 / c1_mean                        # 4.057
    kp_E_mean = (1.0 / d1_mean) / math.pi            # 2.466
    kp_h21_mean = 1.0 / 0.14                         # 7.143
    kp_art_mean = lat["artificial_type1_fits"]["C_art_rc_nls"][0] / math.pi  # 20.80
    kp_cusp_mean = 88.0 / (2.0 * math.sqrt(math.pi)) # 24.82 (Rybak 2025 Eq. 53)
    # Okada & Seto (2026) Eq. 48: m_Z'*delta = 1, mu*delta^2 = pi, R << 1
    kp_os26_mean = 81.0 / (1792.0 * math.pi * (2.0 * math.pi) ** 4) # 9.23e-6

    # LISA AA PLS curve (arXiv:2508.05395v2 Eqs. D.1-D.5, 5.6; SNR=10, T_obs=3 yr)
    f_lisa, om_lisa_noise, om_lisa_pls = lisa_pls_curve(snr_th=10.0, T_obs_yr=3.0)
    np.savetxt(
        data_dir / "lisa_aa_pls_snr10_3yr.csv",
        np.column_stack([f_lisa, om_lisa_noise, om_lisa_pls]),
        delimiter=",",
        header="f_hz,omega_noise_h2,omega_pls_h2",
        comments="",
    )

    # Production resolution (validated by convergence table below!)
    # n_max = 1e9 with n_log=160 captures the entire BOS MD small-loop harmonic band
    # at 1-10 nHz AND reduces the infinite-n RD cusp tail to <0.1%!
    N_MAX = 1000000000
    N_LOG = 160
    N_Z = 800
    N_QUAD = 80
    N_QUAD_LRS = 160

    # ===================================================================
    # 1. VALIDATION: Pure-NG limits, SM DOF effect, 2606.26805, exact/naive
    # ===================================================================
    print("[1/6] Validation suite...")
    f_val = np.geomspace(1.0e-12, 1.0e6, 37)
    val_out = {"f_hz": f_val.tolist()}
    l_ng_11 = ShrinkageLaw(1.0e-11, Gamma=50.0, kappa_p=0.0, sigma=0.0)
    bos_ng_sm = omega_gw_h2(f_val, l_ng_11, cosmo, model="BOS", n_max=N_MAX, n_z=N_Z)
    bos_ng_const = omega_gw_h2(f_val, l_ng_11, cosmo_c, model="BOS", n_max=N_MAX, n_z=N_Z, pure_ng_closed_form=True)
    bos_ng_char_c = omega_gw_h2(f_val, l_ng_11, cosmo_c, model="BOS", n_max=N_MAX, n_z=N_Z)
    vos_ng_sm = omega_gw_h2(f_val, l_ng_11, cosmo, model="VOS", n_max=N_MAX, n_z=N_Z)
    lrs_ng_cf = omega_gw_h2(f_val, l_ng_11, cosmo_c, model="LRS", n_max=N_MAX, n_z=N_Z, pure_ng_closed_form=True, use_ell_min_rc=False)
    lrs_ng_char = omega_gw_h2(f_val, l_ng_11, cosmo_c, model="LRS", n_max=N_MAX, n_z=N_Z, n_quad_md=N_QUAD, use_ell_min_rc=False)
    c1_ng_cf = omega_gw_h2(f_val, l_ng_11, cosmo_c, model="C1", n_max=N_MAX, n_z=N_Z, pure_ng_closed_form=True, use_ell_min_rc=False)
    # Check VOS / BOS ratio in LISA band [1e-4, 1e-1] Hz
    m_lisa = (f_val >= 1e-4) & (f_val <= 1e-1)
    vos_bos_ratio = float(np.mean(vos_ng_sm[m_lisa] / bos_ng_sm[m_lisa]))
    sm_dof_ratio_mhz = float(np.interp(1e-3, f_val, bos_ng_sm / bos_ng_const))
    sm_dof_ratio_10hz = float(np.interp(10.0, f_val, bos_ng_sm / bos_ng_const))
    bos_char_cf_ratio_mhz = float(np.interp(1e-3, f_val, bos_ng_char_c / bos_ng_const))

    # Reproduce Okada & Seto (2026) arXiv:2606.26805 Fig. 3 (sigma = 1/3)
    # Note: Eq. (50) divides by sqrt(8*Gmu)*M_P and states Gmu=1e-21 => v=O(10^8) GeV,
    # proving Okada & Seto's M_P is the REDUCED Planck mass 2.435e18 GeV (M_PLANCK_RED_GEV).
    l_p_s = HBAR_GEV_S / M_PLANCK_RED_GEV
    f_os = np.geomspace(1.0e-10, 1.0e14, 49)
    os_specs = {}
    for Gmu_os, lcr_list in [(1e-13, [0.0, 1e20, 1e30, 1e40]), (1e-17, [0.0, 1e30, 1e40]), (1e-21, [0.0, 1e30, 1e40])]:
        for lcr_mp in lcr_list:
            key = f"Gmu_{Gmu_os:.0e}_lcr_{lcr_mp:.0e}"
            if lcr_mp == 0.0:
                lw = ShrinkageLaw(Gmu_os, Gamma=50.0, kappa_p=0.0, sigma=0.0)
            else:
                lw = ShrinkageLaw(Gmu_os, Gamma=50.0, sigma=1.0 / 3.0, ell_cr_override_s=lcr_mp * l_p_s)
            sp = omega_gw_h2(f_os, lw, cosmo, model="BOS", n_max=N_MAX, n_log=N_LOG, n_z=600, use_ell_min_rc=False)
            os_specs[key] = {
                "spec": sp.tolist(),
                "f_cut_analytic": analytic_cutoff_freq(lw, cosmo)["f_cut_hz"] if lcr_mp > 0 else None,
            }

    # Verify exact analytic RD plateau formula vs numerical quadrature across Gmu and kappa_p
    plat_checks = []
    f_p = np.array([1.0e-2])
    for Gmu_t, kp_t in [(1e-7, 0.0), (1e-7, 4.057), (1e-7, 0.1), (1e-7, 0.01), (1e-9, 4.057), (1e-11, 4.057)]:
        Gam = Gamma_net_mean if kp_t > 0 else 50.0
        lw = ShrinkageLaw(Gmu_t, Gamma=Gam, kappa_p=kp_t, sigma=0.0)
        num = float(omega_gw_h2(f_p, lw, cosmo_c, model="BOS", n_max=N_MAX, n_log=N_LOG, n_z=1200)[0])
        ana = analytic_rd_plateau_sigma0(Gmu_t, Gam, kp_t, cosmo_c)
        # Apply infinite-n tail factor for pure cusp n_max=1e9: 1 - 3*(1e9)^(-1/3)/zeta(4/3) = 0.99917
        tail_corr = 1.0 - (3.0 / 3.60093775) * (float(N_MAX) ** (-1.0 / 3.0))
        plat_checks.append({
            "Gmu": Gmu_t, "kappa_p": kp_t, "Gamma": Gam,
            "num": num, "ana": ana, "num_over_ana": num / ana,
            "num_over_ana_tail_corrected": num / (ana * tail_corr),
        })

    # Naive BOS replacement check
    lw_s0_7 = ShrinkageLaw(1e-7, Gamma=Gamma_net_mean, kappa_p=kp_L_mean, sigma=0.0)
    num_exact_7 = float(omega_gw_h2(f_p, lw_s0_7, cosmo_c, model="BOS", n_max=N_MAX, n_log=N_LOG, n_z=1200)[0])
    num_naive_7 = float(omega_gw_h2(f_p, lw_s0_7, cosmo_c, model="BOS", n_max=N_MAX, n_log=N_LOG, n_z=1200, naive_bos_replace=True)[0])
    theo_naive_ratio = ((0.1 + kp_L_mean + Gamma_net_mean * 1e-7) / 0.1) ** 1.5

    val_out.update({
        "bos_ng_sm": bos_ng_sm.tolist(),
        "bos_ng_const": bos_ng_const.tolist(),
        "bos_ng_char_const": bos_ng_char_c.tolist(),
        "vos_ng_sm": vos_ng_sm.tolist(),
        "lrs_ng_cf": lrs_ng_cf.tolist(),
        "lrs_ng_char": lrs_ng_char.tolist(),
        "c1_ng_cf": c1_ng_cf.tolist(),
        "vos_over_bos_lisa_mean": vos_bos_ratio,
        "sm_dof_over_const_1mHz": sm_dof_ratio_mhz,
        "sm_dof_over_const_10Hz": sm_dof_ratio_10hz,
        "bos_char_over_cf_const_1mHz": bos_char_cf_ratio_mhz,
        "okada_seto_f_hz": f_os.tolist(),
        "okada_seto_specs": os_specs,
        "plateau_checks": plat_checks,
        "naive_bos_check": {
            "num_exact": num_exact_7,
            "num_naive": num_naive_7,
            "ratio_num": num_exact_7 / num_naive_7,
            "ratio_theory": theo_naive_ratio,
        },
    })
    (data_dir / "validation.json").write_text(json.dumps(val_out, indent=2))
    print(f"   VOS/BOS(LISA)={vos_bos_ratio:.4f}, char/CF(1mHz)={bos_char_cf_ratio_mhz:.4f}, SM/const(1mHz)={sm_dof_ratio_mhz:.4f}, exact/naive={num_exact_7/num_naive_7:.2f} (theory {theo_naive_ratio:.2f})")

    # ===================================================================
    # 2. CONVERGENCE TABLES (run one size beyond relied-on values!)
    # ===================================================================
    print("[2/6] Convergence tests...")
    f_conv = np.array([1.0e-15, 1.0e-9, 1.0e-8, 1.0e-3, 1.0e2])
    conv = {"f_hz": f_conv.tolist()}
    # (a) n_max convergence (pure NG and sigma=0 at Gmu=1e-7)
    conv["n_max_ng"] = {}
    conv["n_max_s0"] = {}
    l_ng7 = ShrinkageLaw(1e-7, Gamma=50.0, kappa_p=0.0, sigma=0.0)
    for nm in [1000, 10000, 100000, 1000000, 10000000, 1000000000, 10000000000]:
        conv["n_max_ng"][str(nm)] = omega_gw_h2(f_conv, l_ng7, cosmo, n_max=nm, n_log=N_LOG, n_z=800).tolist()
        conv["n_max_s0"][str(nm)] = omega_gw_h2(f_conv, lw_s0_7, cosmo, n_max=nm, n_log=N_LOG, n_z=800).tolist()
    # (b) n_z convergence (sigma=0 and sigma=1 at Gmu=1e-10)
    l_s1_10 = ShrinkageLaw(1e-10, Gamma=Gamma_art_mean, kappa_p=kp_art_mean, sigma=1.0, lam=0.5)
    conv["n_z_s0"] = {}
    conv["n_z_s1"] = {}
    for nz in [400, 800, 1600, 3200]:
        conv["n_z_s0"][str(nz)] = omega_gw_h2(f_conv, lw_s0_7, cosmo, n_max=N_MAX, n_log=N_LOG, n_z=nz).tolist()
        conv["n_z_s1"][str(nz)] = omega_gw_h2(np.array([1e-9, 1e-3, 1e2, 1e6]), l_s1_10, cosmo, n_max=N_MAX, n_log=N_LOG, n_z=nz).tolist()
    # (c) n_quad_md convergence (BOS MD sigma=0 at f=1e-15,1e-12,1e-9 and LRS sigma=0)
    f_md_c = np.array([1.0e-15, 1.0e-12, 1.0e-9])
    conv["n_quad_bos_md"] = {}
    conv["n_quad_lrs"] = {}
    for nq in [40, 80, 160, 320]:
        conv["n_quad_bos_md"][str(nq)] = omega_gw_h2(f_md_c, lw_s0_7, cosmo, model="BOS", n_max=N_MAX, n_log=N_LOG, n_z=N_Z, n_quad_md=nq).tolist()
        conv["n_quad_lrs"][str(nq)] = omega_gw_h2(np.array([1e-9, 1e-3, 1e2]), ShrinkageLaw(1e-10, Gamma=Gamma_net_mean, kappa_p=kp_L_mean, sigma=0.0), cosmo, model="LRS", n_max=N_MAX, n_log=N_LOG, n_z=400, n_quad_md=nq).tolist()
    (data_dir / "convergence.json").write_text(json.dumps(conv, indent=2))

    # ===================================================================
    # 3. MAIN MULTI-REGIME CATALOG (Gmu x f x sigma)
    # ===================================================================
    print("[3/6] Main spectrum catalog across sigma=0, 1, 1/2, 1/3, NG...")
    f_full = np.geomspace(1.0e-17, 1.0e10, 109)  # 4 points per decade
    Gmu_grid = [1e-15, 1e-13, 1e-11, 1e-10, 1e-9, 1e-7, 2e-7, 1e-6]

    catalog = {
        "f_hz": f_full.tolist(),
        "Gmu_grid": Gmu_grid,
        "parameters": {
            "Gamma_ng": Gamma_ng,
            "Gamma_net_mean": Gamma_net_mean, "Gamma_net_se": Gamma_net_se,
            "Gamma_art_mean": Gamma_art_mean, "Gamma_art_se": Gamma_art_se,
            "kappa_p_L_bb2025": kp_L_mean,
            "kappa_p_E_pi_bb2025": kp_E_mean,
            "kappa_p_h2021": kp_h21_mean,
            "kappa_p_art_type1": kp_art_mean,
            "kappa_p_cusp_rybak2025": kp_cusp_mean,
            "kappa_p_os2026": kp_os26_mean,
            "lambda_default": 0.5,
        },
        "models": {},
    }

    for Gmu in Gmu_grid:
        gk = f"{Gmu:.1e}"
        catalog["models"][gk] = {}
        specs = {
            "pure_NG": ShrinkageLaw(Gmu, Gamma=Gamma_ng, kappa_p=0.0, sigma=0.0),
            "sigma0_bb2025_L0": ShrinkageLaw(Gmu, Gamma=Gamma_net_mean, kappa_p=kp_L_mean, sigma=0.0),
            "sigma0_bb2025_Epi": ShrinkageLaw(Gmu, Gamma=Gamma_net_mean, kappa_p=kp_E_mean, sigma=0.0),
            "sigma0_h2021": ShrinkageLaw(Gmu, Gamma=Gamma_net_mean, kappa_p=kp_h21_mean, sigma=0.0),
            "sigma1_art_TypeI": ShrinkageLaw(Gmu, Gamma=Gamma_art_mean, kappa_p=kp_art_mean, sigma=1.0, lam=0.5),
            "sigma0p5_cusp_R25": ShrinkageLaw(Gmu, Gamma=Gamma_ng, kappa_p=kp_cusp_mean, sigma=0.5, lam=0.5),
            "sigma0p33_OS26": ShrinkageLaw(Gmu, Gamma=Gamma_ng, kappa_p=kp_os26_mean, sigma=1.0 / 3.0, lam=0.5),
        }
        for name, lw in specs.items():
            # Use slightly faster n_z for secondary Gmu values, full N_Z for key benchmarks
            nz_use = N_Z if Gmu in (1e-13, 1e-10, 1e-7, 2e-7) else 600
            nm_use = N_MAX
            sp = omega_gw_h2(f_full, lw, cosmo, model="BOS", n_max=nm_use, n_log=N_LOG, n_z=nz_use)
            catalog["models"][gk][name] = {
                "omega_gw_h2": sp.tolist(),
                "scales": analytic_cutoff_freq(lw, cosmo),
            }
        # Also store single-scale MD control for sigma0 at Gmu = 1e-7, 1e-10
        if Gmu in (1e-10, 1e-7):
            sp_ss = omega_gw_h2(f_full, specs["sigma0_bb2025_L0"], cosmo, model="BOS", n_max=N_MAX, n_z=N_Z, single_scale_md=True)
            catalog["models"][gk]["sigma0_bb2025_L0_singleScaleMD"] = {"omega_gw_h2": sp_ss.tolist()}
            # Also FV-extrapolated sigma_fv = +b1_fv = +0.0754 (since dt/L0 = exp(b0)*L0^b1*(L0/LB)^b2 => -dL/dt ~ (r_c/L)^(+b1))
            b0_fv, b1_fv = lat["finite_volume_diagnostics"]["ln_dt_over_L0_vs_lnL0_lnWrap"]["beta"][:2]
            kp_fv_rc = math.exp(-b0_fv) * (2.0 ** (0.5 * b1_fv))  # L_tilde_0 = (L/r_c)/sqrt(2) => kappa_p(r_c) = exp(-b0)*2^(+b1/2)
            lw_fv = ShrinkageLaw(Gmu, Gamma=Gamma_net_mean, kappa_p=kp_fv_rc, sigma=b1_fv, lam=0.5)
            sp_fv = omega_gw_h2(f_full, lw_fv, cosmo, model="BOS", n_max=N_MAX, n_z=N_Z)
            catalog["models"][gk]["sigma_fv_extrap"] = {
                "omega_gw_h2": sp_fv.tolist(),
                "kappa_p_at_rc": kp_fv_rc,
                "sigma_fv": b1_fv,
            }

    (data_dir / "template_catalog.json").write_text(json.dumps(catalog))

    # Write compact CSV for the benchmark Gmu=1e-7 and 1e-10 curves
    with open(data_dir / "template_benchmarks.csv", "w", newline="") as f:
        w = csv.writer(f)
        cols = ["f_hz"]
        for gk in ("1.0e-07", "1.0e-10"):
            for nm in ("pure_NG", "sigma0_bb2025_L0", "sigma0_bb2025_Epi", "sigma0_h2021", "sigma1_art_TypeI", "sigma0p5_cusp_R25", "sigma0p33_OS26"):
                cols.append(f"{nm}_Gmu_{gk}")
        w.writerow(cols)
        for i, fv in enumerate(f_full):
            row = [f"{fv:.6e}"]
            for gk in ("1.0e-07", "1.0e-10"):
                for nm in ("pure_NG", "sigma0_bb2025_L0", "sigma0_bb2025_Epi", "sigma0_h2021", "sigma1_art_TypeI", "sigma0p5_cusp_R25", "sigma0p33_OS26"):
                    row.append(f"{catalog['models'][gk][nm]['omega_gw_h2'][i]:.6e}")
            w.writerow(row)

    # ===================================================================
    # 4. CORRELATED MONTE CARLO ERROR PROPAGATION (N_MC = 500, 2000, 5000)
    # ===================================================================
    print("[4/6] Correlated Monte Carlo error propagation (N_MC=5000)...")
    rng = np.random.default_rng(20261226)
    f_mc = np.geomspace(1.0e-17, 1.0e10, 55)
    Gmu_mc_ref = 1.0e-7

    # Exact baseline shape for sigma=0 (since kappa_p >> alpha, shape is independent of Gamma_net
    # and scales EXACTLY as Gamma_net / kappa_p to <0.5% for all kappa_p in [1.5, 12]!)
    base_s0 = omega_gw_h2(f_mc, ShrinkageLaw(Gmu_mc_ref, Gamma=Gamma_net_mean, kappa_p=kp_L_mean, sigma=0.0), cosmo, n_max=N_MAX, n_log=N_LOG, n_z=N_Z)
    chk_lo = omega_gw_h2(np.array([1e-3, 1e-15]), ShrinkageLaw(Gmu_mc_ref, Gamma=Gamma_net_mean, kappa_p=2.0, sigma=0.0), cosmo, n_max=N_MAX, n_log=N_LOG, n_z=N_Z)
    chk_hi = omega_gw_h2(np.array([1e-3, 1e-15]), ShrinkageLaw(Gmu_mc_ref, Gamma=Gamma_net_mean, kappa_p=8.0, sigma=0.0), cosmo, n_max=N_MAX, n_log=N_LOG, n_z=N_Z)
    ref_2 = omega_gw_h2(np.array([1e-3, 1e-15]), ShrinkageLaw(Gmu_mc_ref, Gamma=Gamma_net_mean, kappa_p=kp_L_mean, sigma=0.0), cosmo, n_max=N_MAX, n_log=N_LOG, n_z=N_Z)
    scaling_err_lo = float(np.max(np.abs((chk_lo / ref_2) / (kp_L_mean / 2.0) - 1.0)))
    scaling_err_hi = float(np.max(np.abs((chk_hi / ref_2) / (kp_L_mean / 8.0) - 1.0)))

    # Draw 5000 correlated samples of (c1, d1) from bootstrap covariance + P_GW_tilde ~ N(54, 16) truncated > 5
    cov_c1d1 = np.array(lat["network_fits"]["cov_boot_c1_d1"])
    mc_out = {"f_hz": f_mc.tolist(), "Gmu_ref": Gmu_mc_ref, "scaling_err_kp2": scaling_err_lo, "scaling_err_kp8": scaling_err_hi, "n_mc_convergence": {}}
    # Also draw (b0_fv, b1_fv, b2_fv) from FV regression covariance
    beta_fv = np.array(lat["finite_volume_diagnostics"]["ln_dt_over_L0_vs_lnL0_lnWrap"]["beta"])
    cov_fv = np.array(lat["finite_volume_diagnostics"]["ln_dt_over_L0_vs_lnL0_lnWrap"]["cov_hc3"])
    # Also draw sigma=1 Type I parameters from NLS bootstrap covariance
    art_nls_L = lat["artificial_type1_fits"]["nls_L"]
    art_nls_E = lat["artificial_type1_fits"]["nls_E"]
    mu_art = np.array([art_nls_L["A"], art_nls_L["alpha"], art_nls_E["B"], art_nls_E["beta"]])
    cov_art = np.array(lat["artificial_type1_fits"]["cov_boot_nls_A_alpha_B_beta"])

    Gmu_cut_grid = np.geomspace(1.0e-18, 1.0e-6, 49)
    mc_out["Gmu_cut_grid"] = Gmu_cut_grid.tolist()

    for n_mc in [500, 2000, 5000]:
        draws_c1d1 = rng.multivariate_normal([c1_mean, d1_mean], cov_c1d1, size=n_mc)
        draws_c1 = np.clip(draws_c1d1[:, 0], 0.05, 1.0)
        draws_d1 = np.clip(draws_c1d1[:, 1], 0.03, 0.5)
        draws_pgw = rng.normal(p_gw_net_mean, p_gw_net_se, size=n_mc)
        draws_pgw = draws_pgw[draws_pgw > 5.0]
        while len(draws_pgw) < n_mc:
            extra = rng.normal(p_gw_net_mean, p_gw_net_se, size=n_mc)
            draws_pgw = np.concatenate([draws_pgw, extra[extra > 5.0]])
        draws_pgw = draws_pgw[:n_mc]
        draws_Gam = 8.0 * draws_pgw / math.pi

        # Exact factor relative to baseline (Gamma_net_mean / kp_L_mean)
        fac_L = (draws_Gam * draws_c1) / (Gamma_net_mean * c1_mean)
        fac_Epi = (draws_Gam * (math.pi * draws_d1)) / (Gamma_net_mean * c1_mean)
        # Check systematic envelope combining 2408.02364 (L0 and E/pi) and 2103.16248 (c1=0.14+/-0.04)
        draws_c1_h21 = np.clip(rng.normal(0.14, 0.04, size=n_mc), 0.03, 0.4)
        fac_h21 = (draws_Gam * draws_c1_h21) / (Gamma_net_mean * c1_mean)
        # Combined mixture (equal weight on bb2025_L0, bb2025_Epi, h2021) for full systematic+stat envelope
        fac_comb = np.concatenate([fac_L, fac_Epi, fac_h21])

        # Record convergence quantiles of the RD plateau amplitude at Gmu=1e-7
        q_L = np.percentile(fac_L * base_s0[np.argmin(np.abs(f_mc - 1e-3))], [5, 16, 50, 84, 95])
        mc_out["n_mc_convergence"][str(n_mc)] = {
            "sigma0_L0_1mHz_q": q_L.tolist(),
            "sigma0_L0_fac_mean": float(np.mean(fac_L)),
            "sigma0_L0_fac_sd": float(np.std(fac_L, ddof=1)),
        }

        if n_mc == 5000:
            mc_out["sigma0_L0_band"] = quantiles_dict(fac_L[:, None] * base_s0[None, :])
            mc_out["sigma0_Epi_band"] = quantiles_dict(fac_Epi[:, None] * base_s0[None, :])
            mc_out["sigma0_h21_band"] = quantiles_dict(fac_h21[:, None] * base_s0[None, :])
            mc_out["sigma0_combined_sys_stat_band"] = quantiles_dict(fac_comb[:, None] * base_s0[None, :])
            mc_out["sigma0_ratio_coeff_L0"] = quantiles_dict(draws_Gam * draws_c1).copy()
            mc_out["sigma0_ratio_coeff_Epi"] = quantiles_dict(draws_Gam * math.pi * draws_d1).copy()

            # FV-regression band on kappa_p(L) and sigma_fv = -b1_fv
            draws_fv = rng.multivariate_normal(beta_fv, cov_fv, size=n_mc)
            b0_d, b1_d = draws_fv[:, 0], draws_fv[:, 1]
            # At L/r_c = 1e20 (cosmic horizon scale ~ 10^-1 s at Gmu=1e-10):
            # dt/L = exp(b0) * (L/r_c / sqrt(2))^b1 (for L0/LB = 1)
            L_rc_eval = np.geomspace(1e3, 1e35, 33)
            dtL_fv = np.exp(b0_d[:, None]) * ((L_rc_eval[None, :] / math.sqrt(2.0)) ** b1_d[:, None])
            mc_out["fv_extrap_L_over_rc"] = L_rc_eval.tolist()
            mc_out["fv_extrap_dt_over_L"] = quantiles_dict(dtL_fv)
            mc_out["fv_extrap_b1"] = quantiles_dict(b1_d)

            # Type I sigma=1 MC for C_art(r_c), delta, and f_cut(Gmu, lam=0.5)
            # Compute also Type II systematic using reported (A*1e3=33+/-12, B*1e3=3.4+/-2.5)
            draws_art = rng.multivariate_normal(mu_art, cov_art, size=n_mc)
            A_d = np.clip(draws_art[:, 0], 1e-4, 0.2)
            B_d = np.clip(draws_art[:, 2], 1e-4, 0.1)
            C_rc_d = math.sqrt(2.0) * 0.5 / np.sqrt(A_d * B_d)
            Pgw_art_d = np.clip(rng.normal(p_gw_art_mean, p_gw_art_se, size=n_mc), 10.0, 40.0)
            # Compute f_cut(Gmu) using exact cosmology for a subset of 400 draws (fast & exact!)
            f_cut_s1_draws = np.zeros((400, len(Gmu_cut_grid)))
            for j in range(400):
                G_art_j = 8.0 * Pgw_art_d[j] / math.pi
                kp_j = C_rc_d[j] / math.pi
                for ig, gg in enumerate(Gmu_cut_grid):
                    lw_j = ShrinkageLaw(float(gg), Gamma=G_art_j, kappa_p=float(kp_j), sigma=1.0, lam=0.5)
                    f_cut_s1_draws[ig if False else j, ig] = analytic_cutoff_freq(lw_j, cosmo)["f_cut_hz"]
            mc_out["f_cut_sigma1_lam0p5"] = quantiles_dict(f_cut_s1_draws)
            # Also deterministic f_cut for sigma=1 (lam=0.5 and lam=1e-4), sigma=1/2 (Rybak 2025), sigma=1/3 (OS26)
            fc_s1_lam_lo = [analytic_cutoff_freq(ShrinkageLaw(float(gg), Gamma_art_mean, kp_art_mean, 1.0, 1e-4), cosmo)["f_cut_hz"] for gg in Gmu_cut_grid]
            fc_s05 = [analytic_cutoff_freq(ShrinkageLaw(float(gg), Gamma_ng, kp_cusp_mean, 0.5, 0.5), cosmo)["f_cut_hz"] for gg in Gmu_cut_grid]
            fc_s033 = [analytic_cutoff_freq(ShrinkageLaw(float(gg), Gamma_ng, kp_os26_mean, 1.0 / 3.0, 0.5), cosmo)["f_cut_hz"] for gg in Gmu_cut_grid]
            # Type II cutoff curve (using C_rc = sqrt(2)*47 = 66.5 +/- 26.9)
            fc_s1_t2 = [analytic_cutoff_freq(ShrinkageLaw(float(gg), Gamma_art_mean, 47.0 * math.sqrt(2.0) / math.pi, 1.0, 0.5), cosmo)["f_cut_hz"] for gg in Gmu_cut_grid]
            mc_out["f_cut_sigma1_lam1e-4"] = fc_s1_lam_lo
            mc_out["f_cut_sigma1_type2_lam0p5"] = fc_s1_t2
            mc_out["f_cut_sigma0p5_cusp"] = fc_s05
            mc_out["f_cut_sigma0p5_cusp_alt_312"] = [analytic_cutoff_freq(ShrinkageLaw(float(gg), Gamma_ng, 2.0 * math.sqrt(math.pi) * 88.0, 0.5, 0.5), cosmo)["f_cut_hz"] for gg in Gmu_cut_grid]
            mc_out["f_cut_sigma0p33_OS26"] = fc_s033

    # Clean up unused variable
    pass
    (data_dir / "mc_bands.json").write_text(json.dumps(mc_out, indent=2))
    print(f"   Scaling accuracy check: kp=2 err={scaling_err_lo:.4%}, kp=8 err={scaling_err_hi:.4%}")
    print(f"   sigma=0 Gmu=1e-7 1mHz 95% CI (L0): [{mc_out['sigma0_L0_band']['q025'][np.argmin(np.abs(f_mc-1e-3))]:.3e}, {mc_out['sigma0_L0_band']['q975'][np.argmin(np.abs(f_mc-1e-3))]:.3e}]")

    # 5. LPF / alpha / q / smoothed-P_n SENSITIVITY SWEEP (sigma = 0)
    print("[5/6] LPF, alpha, harmonic-shape sensitivity sweep...")
    f_sens = np.geomspace(1.0e-17, 1.0e10, 55)
    lw_s0_10 = ShrinkageLaw(1.0e-10, Gamma=Gamma_net_mean, kappa_p=kp_L_mean, sigma=0.0)
    sens = {"f_hz": f_sens.tolist(), "Gmu": 1.0e-10}
    sens["BOS_q43"] = omega_gw_h2(f_sens, lw_s0_10, cosmo, model="BOS", q=4.0 / 3.0, n_max=N_MAX, n_log=N_LOG, n_z=600).tolist()
    sens["BOS_q53"] = omega_gw_h2(f_sens, lw_s0_10, cosmo, model="BOS", q=5.0 / 3.0, n_max=N_MAX, n_log=N_LOG, n_z=600).tolist()
    sens["BOS_q20"] = omega_gw_h2(f_sens, lw_s0_10, cosmo, model="BOS", q=2.0, n_max=N_MAX, n_log=N_LOG, n_z=600).tolist()
    sens["BOS_smoothed"] = omega_gw_h2(f_sens, lw_s0_10, cosmo, model="BOS", smoothed_P=True, n_max=N_MAX, n_log=N_LOG, n_z=600).tolist()
    sens["VOS_q43"] = omega_gw_h2(f_sens, lw_s0_10, cosmo, model="VOS", q=4.0 / 3.0, n_max=N_MAX, n_log=N_LOG, n_z=600).tolist()
    # LRS with unphysical NG gamma_c (violates energy conservation by ~1.9e6x!)
    sens["LRS_q43_unphys_gammac"] = omega_gw_h2(f_sens, lw_s0_10, cosmo, model="LRS", q=4.0 / 3.0, n_max=N_MAX, n_log=N_LOG, n_z=400, n_quad_md=N_QUAD_LRS).tolist()
    # Energy-conserving truncated LRS: match int ell*f_LRS d(ell) to BOS in RD (0.2879 mu/t^3) & MD (0.1897 mu/t^3)
    I_bos_r = 92.126 * 0.05 / 16.0
    I_bos_m = 5.34 * (0.06**0.31) / (0.31 * 3.0**3.31)
    pref_lrs_r = 0.21 * (0.5**1.4) * (1.5 - 0.4 - 1.0)
    pref_lrs_m = 0.09 * ((1.0 / 3.0) ** 1.59) * (2.0 - 0.59 - 1.0)
    gmin_econ_r = (I_bos_r * 0.6 / pref_lrs_r + 0.1**(-0.6)) ** (-1.0 / 0.6)
    gmin_econ_m = (I_bos_m * 0.41 / pref_lrs_m + 0.18**(-0.41)) ** (-1.0 / 0.41)
    sens["LRS_econ_params"] = {
        "I_bos_rad": I_bos_r, "I_bos_mat": I_bos_m,
        "I_lrs_raw_rad": pref_lrs_r * (((20.0 * 1e-10**1.4) ** (-0.6)) - 0.1**(-0.6)) / 0.6,
        "I_lrs_raw_mat": pref_lrs_m * (((20.0 * 1e-10**1.59) ** (-0.41)) - 0.18**(-0.41)) / 0.41,
        "gamma_min_econ_rad": gmin_econ_r,
        "gamma_min_econ_mat": gmin_econ_m,
    }
    sens["LRS_q43_econ"] = omega_gw_h2(
        f_sens, lw_s0_10, cosmo, model="LRS", q=4.0 / 3.0, n_max=N_MAX, n_log=N_LOG, n_z=400, n_quad_md=N_QUAD_LRS,
        lrs_gamma_min_rad=gmin_econ_r, lrs_gamma_min_mat=gmin_econ_m,
    ).tolist()
    sens["BOS_alpha0p03"] = omega_gw_h2(f_sens, lw_s0_10, cosmo, model="BOS", alpha_H=0.015, C_bos=92.126 * (0.05 / 0.015), n_max=N_MAX, n_log=N_LOG, n_z=600).tolist()
    sens["BOS_alpha0p30"] = omega_gw_h2(f_sens, lw_s0_10, cosmo, model="BOS", alpha_H=0.15, C_bos=92.126 * (0.05 / 0.15), n_max=N_MAX, n_log=N_LOG, n_z=600).tolist()
    sens["BOS_no_sm_dof"] = omega_gw_h2(f_sens, lw_s0_10, cosmo_c, model="BOS", q=4.0 / 3.0, n_max=N_MAX, n_log=N_LOG, n_z=600).tolist()
    (data_dir / "sensitivity.json").write_text(json.dumps(sens, indent=2))

    # 6. HYBRID f_NG MIXTURES, CROSSOVER, AND OBSERVATIONAL PLANE
    print("[6/6] Hybrid f_NG mixtures, crossover, and (Gmu, f_NG) bounds...")
    # Include exact 2.0e-7 (CMB AH limit) on the grid!
    Gmu_plane = np.unique(np.concatenate([np.geomspace(1.0e-15, 1.0e-6, 37), [2.0e-7]]))
    f_ng_list = [0.0, 1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-3, 0.0295, 0.0425, 0.0921, 1.0]
    hyb_ref_s0 = np.array(catalog["models"]["1.0e-07"]["sigma0_bb2025_L0"]["omega_gw_h2"])
    hyb_ref_s1 = np.array(catalog["models"]["1.0e-07"]["sigma1_art_TypeI"]["omega_gw_h2"])

    # Compute exact RD plateau ratio & crossover f_NG^cross(Gmu) on 37-point Gmu_plane
    plat_ng_arr = np.array([analytic_rd_plateau_sigma0(float(g), Gamma_ng, 0.0, cosmo) for g in Gmu_plane])
    plat_s0_arr = np.array([analytic_rd_plateau_sigma0(float(g), Gamma_net_mean, kp_L_mean, cosmo) for g in Gmu_plane])
    fng_cross_arr = plat_s0_arr / (plat_ng_arr + plat_s0_arr)

    # Compute exact LISA AA SNR=10, LVK O3 (25 Hz), and NANOGrav 15yr bounds in (Gmu, f_NG) plane!
    # At each Gmu, evaluate pure-NG (BOS+SM) and sigma=0 (BOS+SM) over LISA band [3e-5, 0.5] Hz,
    # at f=25 Hz (LVK O3: Omega_GW <= 5.8e-9 => h^2 Omega_GW <= 5.8e-9 * 0.674^2 = 2.635e-9),
    # and compare pure-NG NANOGrav 15yr limit log10 Gmu < -9.71 (stable-n + SMBHB, arXiv:2306.16219).
    f_lisa_eval = np.geomspace(1e-4, 1e-1, 13)
    pls_lisa_eval = np.interp(f_lisa_eval, f_lisa, om_lisa_pls)
    f_lvk = np.array([25.0])
    lvk_limit_h2 = 5.8e-9 * (H_LITTLE**2)  # 2.635e-9 (arXiv:2101.12248)
    # Also evaluate NANOGrav 15yr reference amplitude at Gmu_lim = 10^-9.71, f = 10 nHz (1e-8 Hz)
    f_pta = np.array([1.0e-8])
    ng15_lim_Gmu = 10.0 ** (-9.71)
    ng15_ref_h2 = float(omega_gw_h2(f_pta, ShrinkageLaw(ng15_lim_Gmu, Gamma=Gamma_ng, kappa_p=0.0, sigma=0.0), cosmo, n_max=N_MAX, n_log=N_LOG, n_z=600)[0])

    fng_lisa_min = np.zeros_like(Gmu_plane)
    fng_lvk_max = np.zeros_like(Gmu_plane)
    fng_pta_max = np.zeros_like(Gmu_plane)
    om_s0_lisa_peak = np.zeros_like(Gmu_plane)
    om_ng_lisa_peak = np.zeros_like(Gmu_plane)
    for i, gg in enumerate(Gmu_plane):
        lw_ng = ShrinkageLaw(float(gg), Gamma=Gamma_ng, kappa_p=0.0, sigma=0.0)
        lw_s0 = ShrinkageLaw(float(gg), Gamma=Gamma_net_mean, kappa_p=kp_L_mean, sigma=0.0)
        sp_ng_l = omega_gw_h2(f_lisa_eval, lw_ng, cosmo, n_max=N_MAX, n_log=N_LOG, n_z=600)
        sp_s0_l = omega_gw_h2(f_lisa_eval, lw_s0, cosmo, n_max=N_MAX, n_log=N_LOG, n_z=600)
        om_s0_lisa_peak[i] = float(np.max(sp_s0_l))
        om_ng_lisa_peak[i] = float(np.max(sp_ng_l))
        need = (pls_lisa_eval - sp_s0_l) / np.maximum(sp_ng_l - sp_s0_l, 1e-300)
        fng_lisa_min[i] = float(np.clip(np.min(need), 0.0, 2.0))

        sp_ng_v = float(omega_gw_h2(f_lvk, lw_ng, cosmo, n_max=N_MAX, n_log=N_LOG, n_z=600)[0])
        sp_s0_v = float(omega_gw_h2(f_lvk, lw_s0, cosmo, n_max=N_MAX, n_log=N_LOG, n_z=600)[0])
        fng_lvk_max[i] = float(np.clip((lvk_limit_h2 - sp_s0_v) / max(sp_ng_v - sp_s0_v, 1e-300), 0.0, 2.0))

        sp_ng_p = float(omega_gw_h2(f_pta, lw_ng, cosmo, n_max=N_MAX, n_log=N_LOG, n_z=600)[0])
        sp_s0_p = float(omega_gw_h2(f_pta, lw_s0, cosmo, n_max=N_MAX, n_log=N_LOG, n_z=600)[0])
        fng_pta_max[i] = float(np.clip((ng15_ref_h2 - sp_s0_p) / max(sp_ng_p - sp_s0_p, 1e-300), 0.0, 2.0))

    hyb_out = {
        "Gmu_plane": Gmu_plane.tolist(),
        "f_ng_list": f_ng_list,
        "plat_ng_h2": plat_ng_arr.tolist(),
        "plat_s0_h2": plat_s0_arr.tolist(),
        "fng_cross_rd": fng_cross_arr.tolist(),
        "om_s0_lisa_peak": om_s0_lisa_peak.tolist(),
        "om_ng_lisa_peak": om_ng_lisa_peak.tolist(),
        "fng_lisa_aa_pls_min": fng_lisa_min.tolist(),
        "fng_lvk_o3_max": fng_lvk_max.tolist(),
        "fng_ng15_10nHz_max": fng_pta_max.tolist(),
        "ng15_ref_h2_at_10nHz_Gmu_m9p71": ng15_ref_h2,
        "lvk_o3_limit_h2_at_25Hz": lvk_limit_h2,
        "cmb_ah_Gmu_limit_95": 2.0e-7,
        "fng_bound_h2021_95": lat["f_NG_bounds"]["hindmarsh2021_0_of_31"]["clopper_pearson_95"],
        "fng_bound_bb2025_95": lat["f_NG_bounds"]["bb2025_0_of_69"]["clopper_pearson_95"],
        "fng_bound_pooled_95": lat["f_NG_bounds"]["pooled_0_of_100"]["clopper_pearson_95"],
    }
    (data_dir / "hybrid_and_bounds.json").write_text(json.dumps(hyb_out, indent=2))

    # ===================================================================
    # FIGURES (5 clean, readable, publication-grade plots)
    # ===================================================================
    # --- Figure 1: Sigma comparison at Gmu = 1e-7 and 1e-10 ---
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.9), sharey=True)
    for ax, gk, title in zip(axes, ("1.0e-07", "1.0e-10"), (r"$G\mu = 10^{-7}$ (near CMB bound)", r"$G\mu = 10^{-10}$ (near NG15 pure-NG bound)")):
        d = catalog["models"][gk]
        ax.loglog(f_full, d["pure_NG"]["omega_gw_h2"], "k-", label=r"Pure NG ($\kappa_p=0, \Gamma=50$)")
        ax.loglog(f_full, d["sigma0p33_OS26"]["omega_gw_h2"], color="#8c564b", ls="-.", label=r"$\sigma=1/3$ (OS26 cusp, $m_{Z'}\delta=1$)")
        ax.loglog(f_full, d["sigma1_art_TypeI"]["omega_gw_h2"], color="#1f77b4", ls="--", label=r"$\sigma=1$ (BB25 Type I kink)")
        ax.loglog(f_full, d["sigma0p5_cusp_R25"]["omega_gw_h2"], color="#2ca02c", ls=":", lw=2.2, label=r"$\sigma=1/2$ (Rybak25 Burden cusp)")
        ax.loglog(f_full, d["sigma0_bb2025_L0"]["omega_gw_h2"], color="#d62728", lw=2.2, label=r"$\sigma=0$ (BB25 network, $L_0$-fit)")
        ax.loglog(f_full, d["sigma0_bb2025_L0_singleScaleMD"]["omega_gw_h2"], color="#ff7f0e", ls="--", lw=1.4, label=r"$\sigma=0$ (single-scale MD control)")
        # LISA PLS & LVK O3 & CMB reference
        ax.loglog(f_lisa, om_lisa_pls, color="0.35", lw=1.5, ls="-", label=r"LISA AA PLS (SNR=10, 3 yr)")
        ax.fill_between(f_lisa, om_lisa_pls, 1e-4, color="0.85", alpha=0.35)
        ax.scatter([25.0], [lvk_limit_h2], marker="v", s=55, color="purple", zorder=5, label=r"LVK O3 95% UL (25 Hz)")
        ax.scatter([1e-8], [ng15_ref_h2], marker="o", s=38, color="darkcyan", zorder=5, label=r"NG15 $\log_{10}G\mu\!=\!-9.71$ (10 nHz)")
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlim(1e-17, 1e10); ax.set_ylim(1e-23, 1e-6)
        ax.set_xlabel(r"Frequency $f$ [Hz]")
        ax.set_title(title)
        ax.grid(True, which="major", alpha=0.25)
    axes[0].set_ylabel(r"$h^2 \Omega_{\rm GW}(f)$")
    axes[0].legend(loc="lower left", fontsize=7.2, framealpha=0.92, ncol=2)
    fig.suptitle(r"Abelian-Higgs Cosmic String SGWB: Generalized Shrinkage Law $\dot\ell = -\Gamma G\mu - \kappa_p (r_c/\ell)^\sigma$ (BOS + SM $g_*$)", y=1.01)
    fig.savefig(fig_dir / "fig1_sigma_comparison.png")
    plt.close(fig)

    # --- Figure 2: MC uncertainty bands (sigma=0) & cutoff frequency f_cut(Gmu) ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 4.9))
    b_L0 = mc_out["sigma0_L0_band"]
    b_Epi = mc_out["sigma0_Epi_band"]
    b_h21 = mc_out["sigma0_h21_band"]
    b_comb = mc_out["sigma0_combined_sys_stat_band"]
    ax1.fill_between(f_mc, b_comb["q025"], b_comb["q975"], color="#d62728", alpha=0.14, label=r"Combined stat+sys 95% band")
    ax1.fill_between(f_mc, b_L0["q16"], b_L0["q84"], color="#d62728", alpha=0.32, label=r"BB25 $L_0$-fit 68% MC ($N_{\rm MC}=5000$)")
    ax1.loglog(f_mc, b_L0["q50"], color="#d62728", lw=2.0, label=r"BB25 $L_0$-fit median ($\kappa_p=4.06$)")
    ax1.loglog(f_mc, b_Epi["q50"], color="#ff7f0e", ls="--", label=r"BB25 $E_{\rm str}/\pi$ median ($\kappa_p=2.47$)")
    ax1.loglog(f_mc, b_h21["q50"], color="#9467bd", ls=":", lw=2.0, label=r"H21 median ($\kappa_p=7.14$)")
    ax1.loglog(f_full, catalog["models"]["1.0e-07"]["sigma_fv_extrap"]["omega_gw_h2"], color="#2ca02c", ls="-.", label=r"FV-extrap ($\sigma_{\rm FV}=+0.075$, $L_0/L_{\rm B}\!\to\!1$)")
    # Naive BOS replacement curve (constant-DOF RD at 268x lower)
    naive_curve = np.array(b_L0["q50"]) / theo_naive_ratio
    ax1.loglog(f_mc, naive_curve, "k--", lw=1.4, label=r"Naive BOS $\Gamma G\mu\!\to\!\kappa_p$ ($268\times$ too low!)")
    ax1.set_xlim(1e-17, 1e10); ax1.set_ylim(1e-20, 1e-9)
    ax1.set_xlabel(r"Frequency $f$ [Hz]"); ax1.set_ylabel(r"$h^2 \Omega_{\rm GW}(f)$")
    ax1.set_title(r"Correlated MC Uncertainty: $\sigma=0$, $G\mu = 10^{-7}$")
    ax1.grid(True, which="major", alpha=0.25)
    ax1.legend(loc="lower left", fontsize=7.6, framealpha=0.92)

    # Panel 2: f_cut_spec(Gmu) across sigma = 1, 1/2, 1/3
    fc1 = mc_out["f_cut_sigma1_lam0p5"]
    ax2.fill_between(Gmu_cut_grid, fc1["q025"], fc1["q975"], color="#1f77b4", alpha=0.22, label=r"$\sigma=1$ Type I 95% MC ($\lambda=0.5$)")
    ax2.loglog(Gmu_cut_grid, fc1["q50"], color="#1f77b4", lw=2.0, label=r"$\sigma=1$ Type I median ($\propto (G\mu)^{1/4}$)")
    ax2.loglog(Gmu_cut_grid, mc_out["f_cut_sigma1_lam1e-4"], color="#1f77b4", ls="--", lw=1.4, label=r"$\sigma=1$ Type I ($\lambda=10^{-4}$)")
    ax2.loglog(Gmu_cut_grid, mc_out["f_cut_sigma0p5_cusp"], color="#2ca02c", ls=":", lw=2.2, label=r"$\sigma=1/2$ Rybak25 ($\kappa_p=24.8$, $\propto (G\mu)^{3/4}$)")
    ax2.loglog(Gmu_cut_grid, mc_out["f_cut_sigma0p5_cusp_alt_312"], color="#2ca02c", ls="--", lw=1.2, alpha=0.75, label=r"$\sigma=1/2$ Rybak25 alt ($\kappa_p=312$)")
    ax2.loglog(Gmu_cut_grid, mc_out["f_cut_sigma0p33_OS26"], color="#8c564b", ls="-.", lw=1.8, label=r"$\sigma=1/3$ OS26 ($m_{Z'}\delta=1$)")
    # Horizontal detector bands
    ax2.axhspan(1e-4, 1e-1, color="#fdae6b", alpha=0.22, label="LISA band (0.1–100 mHz)")
    ax2.axhspan(1.0, 1e3, color="#a1d99b", alpha=0.22, label="LVK / ET / CE band (1–1000 Hz)")
    ax2.axvline(2e-7, color="k", ls=":", lw=1.2)
    ax2.text(1.5e-7, 1e12, "CMB", rotation=90, va="top", ha="right", fontsize=8)
    ax2.set_xlim(1e-18, 1e-6); ax2.set_ylim(1e-5, 1e13)
    ax2.set_xlabel(r"String tension $G\mu$"); ax2.set_ylabel(r"Spectral turnover $f_{\rm cut}^{\rm spec}$ [Hz]")
    ax2.set_title(r"Spectral Turnover $f_{\rm cut}^{\rm spec}(G\mu, \sigma, \lambda)$ (at $t_{\rm emit}\!\sim\!\ell_{\rm cr}/\Gamma G\mu$)")
    ax2.grid(True, which="major", alpha=0.25)
    ax2.legend(loc="lower right", fontsize=7.4, framealpha=0.92)
    fig.savefig(fig_dir / "fig2_mc_uncertainty_bands.png")
    plt.close(fig)

    # --- Figure 3: Hybrid f_NG spectra & (Gmu, f_NG) parameter plane ---
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 4.9))
    cmap = plt.cm.viridis(np.linspace(0.05, 0.95, 8))
    for col, fng in zip(cmap, [0.0, 1e-10, 1e-8, 1e-6, 1e-4, 1e-3, 0.0295, 1.0]):
        sp = (1.0 - fng) * hyb_ref_s0 + fng * hyb_ref_s1
        lbl = r"$f_{\rm NG}=0$ ($\sigma=0$)" if fng == 0 else (r"$f_{\rm NG}=1$ ($\sigma=1$)" if fng == 1 else rf"$f_{{\rm NG}}={fng:g}$")
        ax1.loglog(f_full, sp, color=col, lw=1.9 if fng in (0.0, 0.0295, 1.0) else 1.5, ls="-" if fng != 0.0295 else "--", label=lbl)
    ax1.loglog(f_lisa, om_lisa_pls, "k-", lw=1.4, label="LISA AA PLS (SNR=10)")
    ax1.scatter([25.0], [lvk_limit_h2], marker="v", s=50, color="purple", zorder=5)
    ax1.set_xlim(1e-17, 1e10); ax1.set_ylim(1e-18, 1e-6)
    ax1.set_xlabel(r"Frequency $f$ [Hz]"); ax1.set_ylabel(r"$h^2 \Omega_{\rm GW}(f)$")
    ax1.set_title(r"Hybrid $(1-f_{\rm NG})\Omega^{(\sigma=0)} + f_{\rm NG}\Omega^{(\sigma=1)}$, $G\mu=10^{-7}$")
    ax1.grid(True, which="major", alpha=0.25)
    ax1.legend(loc="lower left", fontsize=7.5, ncol=2, framealpha=0.92)

    # Panel 2: (Gmu, f_NG) plane
    ax2.loglog(Gmu_plane, hyb_out["fng_cross_rd"], color="#d62728", lw=2.0, label=r"Crossover: $f_{\rm NG}\Omega^{\rm NG} = (1-f_{\rm NG})\Omega^{\sigma=0}$ (RD)")
    m_li = fng_lisa_min <= 1.0
    ax2.loglog(Gmu_plane[m_li], fng_lisa_min[m_li], color="#1f77b4", lw=2.0, label=r"LISA AA PLS reach ($\max \Omega / \Omega_{\rm PLS} \geq 1$)")
    ax2.fill_between(Gmu_plane[m_li], fng_lisa_min[m_li], 1.0, color="#1f77b4", alpha=0.12)
    m_pt = fng_pta_max <= 1.0
    ax2.loglog(Gmu_plane[m_pt], fng_pta_max[m_pt], color="darkcyan", ls="--", lw=1.8, label=r"NG15 10 nHz bound ($\log_{10}G\mu_{\rm NG}\!<\!-9.71$)")
    m_lv = fng_lvk_max <= 1.0
    ax2.loglog(Gmu_plane[m_lv], fng_lvk_max[m_lv], color="purple", ls="-.", lw=1.8, label=r"LVK O3 25 Hz bound ($\Omega_{\rm GW}\!\leq\!5.8\times 10^{-9}$)")
    ax2.axhline(hyb_out["fng_bound_pooled_95"], color="k", ls="-", lw=1.4, label=r"Pooled 0/100: $f_{\rm NG} < 0.0295$ (95% CL)")
    ax2.axhline(hyb_out["fng_bound_h2021_95"], color="0.45", ls=":", lw=1.4, label=r"H21 0/31: $f_{\rm NG} < 0.0921$ (95% CL)")
    ax2.axvline(2.0e-7, color="brown", ls=":", lw=1.6, label=r"CMB AH: $G\mu < 2.0\times 10^{-7}$ (95% CL)")
    ax2.set_xlim(1e-15, 1e-6); ax2.set_ylim(1e-16, 1.5)
    ax2.set_xlabel(r"String tension $G\mu$"); ax2.set_ylabel(r"Long-lived loop fraction $f_{\rm NG}$")
    ax2.set_title(r"$(G\mu, f_{\rm NG})$ Constraints and LISA Reach (BOS + SM $g_*$)")
    ax2.grid(True, which="major", alpha=0.25)
    ax2.legend(loc="lower left", fontsize=7.0, framealpha=0.93)
    fig.savefig(fig_dir / "fig3_fng_hybrid_and_bounds.png")
    plt.close(fig)

    # --- Figure 4: BB25 Table 2 finite-volume L0/LB reanalysis ---
    rows_t2 = np.loadtxt(data_dir / "bb2025_table2_network_loops.csv", delimiter=",", skiprows=1)
    LB_t, N_t, dx_t, lstr_t, L0_t, E0_t, dt_t = rows_t2.T
    wrap_t = L0_t / LB_t
    dtL_t = dt_t / L0_t
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.7))
    sc = ax1.scatter(L0_t * math.sqrt(2.0), dtL_t, c=wrap_t, cmap="plasma", s=44, edgecolors="k", lw=0.4)
    cb = plt.colorbar(sc, ax=ax1)
    cb.set_label(r"Periodic wrap ratio $\tilde{L}_0 / \tilde{L}_{\rm B}$")
    ax1.axhline(c1_mean, color="#1f77b4", ls="--", label=rf"BB25 linear $c_1={c1_mean:.3f}\pm{c1_se:.3f}$")
    ax1.axhline(0.14, color="0.4", ls=":", label=r"H21 mean $0.14\pm 0.04$")
    ax1.set_xscale("log")
    ax1.set_xlabel(r"Initial length $L_0 / r_c = \sqrt{2}\,\tilde{L}_0$")
    ax1.set_ylabel(r"Normalized lifetime $\Delta\tau_{\rm dec} / \tilde{L}_0$")
    ax1.set_title(r"BB25 Table 2 ($n=69$): Lifetime Colored by Wrap Ratio")
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="upper left", fontsize=8.2)

    fv = lat["finite_volume_diagnostics"]["ln_dt_over_L0_vs_lnL0_lnWrap"]
    b0, b1, b2 = fv["beta"]
    m_1024 = (N_t == 1024) & (dx_t == 0.25)
    m_2240 = (N_t == 2240) & (dx_t == 0.25)
    m_512 = (N_t == 512) & (dx_t == 0.25)
    ax2.scatter(wrap_t[~(m_1024 | m_2240 | m_512)], dtL_t[~(m_1024 | m_2240 | m_512)], c="0.65", s=34, label="Other boxes")
    ax2.scatter(wrap_t[m_512], dtL_t[m_512], c="#2ca02c", marker="s", s=40, label=r"$N=512$ ($\tilde{L}_{\rm B}=128$)")
    ax2.scatter(wrap_t[m_1024], dtL_t[m_1024], c="#1f77b4", marker="^", s=46, label=r"$N=1024$ ($\tilde{L}_{\rm B}=256$)")
    ax2.scatter(wrap_t[m_2240], dtL_t[m_2240], c="#d62728", marker="D", s=44, label=r"$N=2240$ ($\tilde{L}_{\rm B}=560$)")
    wg = np.geomspace(1.1, 10.5, 50)
    L_med = float(np.median(L0_t))
    fit_line = np.exp(b0) * (L_med**b1) * (wg**b2)
    ax2.loglog(wg, fit_line, "k-", lw=1.8, label=rf"Fit @ med $\tilde L_0$: slope ${b2:.2f}\pm{fv['se_hc3'][2]:.2f}$ (HC3)")
    ax2.set_xscale("log"); ax2.set_yscale("log")
    ax2.set_xlabel(r"Wrap ratio $\tilde{L}_0 / \tilde{L}_{\rm B}$")
    ax2.set_ylabel(r"Normalized lifetime $\Delta\tau_{\rm dec} / \tilde{L}_0$")
    ax2.set_title(r"Finite-Volume Trend ($t_{\rm HC3}=-4.62$, $p_{\rm perm}=5\times 10^{-5}$)")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend(loc="lower left", fontsize=7.6)
    fig.savefig(fig_dir / "fig4_lattice_reanalysis.png")
    plt.close(fig)

    # --- Figure 5: Validation & convergence (4 panels) ---
    fig, ((pa, pb), (pc, pd)) = plt.subplots(2, 2, figsize=(12.2, 8.8))
    # (a) Pure NG BOS/VOS/LRS/C1 + SM DOF
    pa.loglog(f_val, bos_ng_const, "k--", label="BOS const DOF (CF)")
    pa.loglog(f_val, bos_ng_char_c, color="#ff7f0e", ls=":", lw=2.2, label="BOS const DOF (char)")
    pa.loglog(f_val, bos_ng_sm, color="#1f77b4", label=r"BOS SM $g_*(T)$")
    pa.loglog(f_val, vos_ng_sm, color="#2ca02c", ls="-.", label=r"VOS SM $g_*(T)$")
    pa.loglog(f_val, lrs_ng_cf, color="#d62728", label="LRS const DOF (CF, fixed)")
    pa.loglog(f_val, c1_ng_cf, color="#9467bd", ls="--", label="Model C-1 const DOF (CF)")
    pa.set_xlim(1e-12, 1e6); pa.set_ylim(1e-11, 1e-5)
    pa.set_xlabel(r"$f$ [Hz]"); pa.set_ylabel(r"$h^2 \Omega_{\rm GW}(f)$")
    pa.set_title(r"(a) Pure-NG Validation ($G\mu=10^{-11}$)")
    pa.grid(True, alpha=0.25); pa.legend(fontsize=7.3, ncol=2)

    # (b) Okada & Seto (2026) sigma=1/3 cutoff reproduction
    for lcr_mp, ls in [(0.0, ":"), (1e20, "-."), (1e30, "--"), (1e40, "-")]:
        lbl = r"$\ell_{\rm cr}=0$" if lcr_mp == 0 else rf"$\ell_{{\rm cr}} M_P=10^{{{int(math.log10(lcr_mp))}}}$"
        pb.loglog(f_os, os_specs[f"Gmu_1e-13_lcr_{lcr_mp:.0e}"]["spec"], color="#1f77b4", ls=ls, label=f"$10^{{-13}}$, {lbl}")
    for lcr_mp, ls in [(0.0, ":"), (1e30, "--"), (1e40, "-")]:
        lbl = r"$\ell_{\rm cr}=0$" if lcr_mp == 0 else rf"$\ell_{{\rm cr}} M_P=10^{{{int(math.log10(lcr_mp))}}}$"
        pb.loglog(f_os, os_specs[f"Gmu_1e-21_lcr_{lcr_mp:.0e}"]["spec"], color="#2ca02c", ls=ls, label=f"$10^{{-21}}$, {lbl}")
    pb.set_xlim(1e-10, 1e14); pb.set_ylim(1e-20, 1e-8)
    pb.set_xlabel(r"$f$ [Hz]"); pb.set_ylabel(r"$h^2 \Omega_{\rm GW}(f)$")
    pb.set_title(r"(b) Okada & Seto (2026) $\sigma=1/3$ Cutoff Check")
    pb.grid(True, alpha=0.25); pb.legend(fontsize=7.0, ncol=2)

    # (c) LPF, alpha, q sensitivity for sigma=0 (Gmu=1e-10)
    pc.loglog(f_sens, sens["BOS_q43"], "k-", label=r"BOS, $q=4/3$ ($\alpha=0.10$)")
    pc.loglog(f_sens, sens["BOS_q53"], color="#1f77b4", ls="--", label=r"BOS, $q=5/3$ (kink)")
    pc.loglog(f_sens, sens["BOS_q20"], color="#2ca02c", ls=":", lw=2.1, label=r"BOS, $q=2$ (kink-kink)")
    pc.loglog(f_sens, sens["BOS_smoothed"], color="#ff7f0e", ls="-.", label=r"BOS, smoothed $P_n$ proxy")
    pc.loglog(f_sens, sens["VOS_q43"], color="0.45", ls="--", label=r"VOS, $q=4/3$")
    pc.loglog(f_sens, sens["LRS_q43_unphys_gammac"], color="#d62728", ls=":", lw=1.8, label=r"LRS (NG $\gamma_c$, violates $\dot\rho$!)")
    pc.loglog(f_sens, sens["LRS_q43_econ"], color="#d62728", lw=2.0, label=r"LRS (energy-cons. $\gamma_{\min}$)")
    pc.loglog(f_sens, sens["BOS_alpha0p03"], color="#9467bd", ls=":", label=r"BOS, $\alpha=0.03$")
    pc.loglog(f_sens, sens["BOS_alpha0p30"], color="#8c564b", ls="-.", label=r"BOS, $\alpha=0.30$")
    pc.set_xlim(1e-17, 1e10); pc.set_ylim(1e-24, 1e-14)
    pc.set_xlabel(r"$f$ [Hz]"); pc.set_ylabel(r"$h^2 \Omega_{\rm GW}(f)$")
    pc.set_title(r"(c) LPF, $\alpha$, and $P_n$ Sensitivity ($\sigma=0, G\mu=10^{-10}$)")
    pc.grid(True, alpha=0.25); pc.legend(loc="lower left", fontsize=6.9, ncol=2)

    # (d) Numerical convergence (relative error vs finest grid)
    nms = np.array([1000, 10000, 100000, 1000000, 10000000, 1000000000])
    ref_nm_s0 = conv["n_max_s0"]["10000000000"][3]
    ref_nm_s0_nhz = conv["n_max_s0"]["10000000000"][1]
    err_nm_s0 = [max(abs(conv["n_max_s0"][str(k)][3] / ref_nm_s0 - 1.0), 1e-6) for k in nms]
    err_nm_s0_nhz = [max(abs(conv["n_max_s0"][str(k)][1] / ref_nm_s0_nhz - 1.0), 1e-6) for k in nms]
    nzs = np.array([400, 800, 1600])
    ref_nz_s0 = conv["n_z_s0"]["3200"][3]
    err_nz_s0 = [max(abs(conv["n_z_s0"][str(k)][3] / ref_nz_s0 - 1.0), 1e-6) for k in nzs]
    nqs = np.array([40, 80, 160])
    ref_nq = conv["n_quad_bos_md"]["320"][0]
    err_nq = [max(abs(conv["n_quad_bos_md"][str(k)][0] / ref_nq - 1.0), 1e-6) for k in nqs]
    pd.loglog(nms, err_nm_s0, "o-", color="#d62728", label=r"$n_{\max}$ ($\sigma=0$, 1 mHz, ref $10^{10}$)")
    pd.loglog(nms, err_nm_s0_nhz, "s--", color="k", label=r"$n_{\max}$ ($\sigma=0$, 1 nHz, ref $10^{10}$)")
    pd.loglog(nzs, err_nz_s0, "^-.", color="#1f77b4", label=r"$n_z$ ($\sigma=0$, 1 mHz, ref $3200$)")
    pd.loglog(nqs, err_nq, "D:", color="#2ca02c", label=r"$n_{\rm quad}$ (MD, $10^{-15}$ Hz, ref $320$)")
    pd.set_xlabel(r"Grid / Cutoff size"); pd.set_ylabel(r"Relative error vs finest run")
    pd.set_title(r"(d) Numerical Convergence (1 mHz / $10^{-15}$ Hz)")
    pd.grid(True, which="both", alpha=0.25); pd.legend(fontsize=7.6)
    fig.tight_layout()
    fig.savefig(fig_dir / "fig5_validation_convergence.png")
    plt.close(fig)

    print(f"All outputs and 5 figures saved in {time.time() - t_start:.1f} s.")


if __name__ == "__main__":
    main()
