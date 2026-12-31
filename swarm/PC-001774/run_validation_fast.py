"""Fast, checkpointed validation + convergence + breakdown + figures driver for PC-001774.

Reuses already-saved results_limits.json and results_theory.{json,npz} from run_all.py,
and writes results_validation.json incrementally after every subsection so progress is safe.
Uses exact grid-Poisson placement, n_r_bin=48 quadrature, n_t=24 (checked vs 48 & 96),
and includes N=64 -> 128 -> 256 grid convergence + direct real-space P2G (zero FFTs!).

Run with:
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 NUMBA_NUM_THREADS=2 python3 submission/run_validation_fast.py
"""
from __future__ import annotations

import json
import os
import sys
import time

os.environ.setdefault("OMP_NUM_THREADS", "2")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "2")
os.environ.setdefault("NUMBA_NUM_THREADS", "2")

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.special import sici

from atomic_cosmo import (
    MPC_TO_CM,
    MYR_TO_S,
    Cosmology,
    XRaySpectrum,
    integrate_unheated_background,
    sigma_hi_verner,
)
from propagator import CosmicDawnModel
from run_all import _avg_sims, _build_static_precomp, make_figures, run_delta_tau_check
from simulations import run_direct_realspace_simulation


def save_val(val: dict) -> None:
    tmp = os.path.join(HERE, "results_validation.json.tmp")
    dst = os.path.join(HERE, "results_validation.json")
    with open(tmp, "w") as f:
        json.dump(val, f, indent=2)
    os.replace(tmp, dst)


def main() -> None:
    t_start = time.time()
    cosmo = Cosmology()
    unh = integrate_unheated_background(cosmo)
    T35, x35 = float(unh.sol(35.0)[0]), float(unh.sol(35.0)[1])
    spec = XRaySpectrum(E_min=200.0, E_max=3000.0, alpha_x=1.5, n_E=48)
    eps_bar = 3.0e38
    val: dict = {
        "eps_bar_erg_s_cMpc3": eps_bar,
        "depletion_mode_primary": "coionized",
        "include_collisional": True,
        "notes": "Primary model includes local neutral-gas depletion (co-ionized H I+He I primary; H I-only bracket) AND Cen (1992) H I collisional-excitation (Ly-alpha) cooling + H I collisional ionization (& ionization cooling), integrated per cell via hybrid RK4 / adaptive L-stable 2-stage SDIRK2. n_t=24, n_sub=2 baseline (checked vs n_t=48, 96 and n_sub=1, 2, 4); n_r_bin=48 throughout.",
    }

    m_base = CosmicDawnModel(
        cosmo, spec, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=1.0, L_mean_erg_s=eps_bar, f_d=1.0, r_min_cMpc=0.0,
        depletion_mode="coionized", n_z_table=120, n_t_int=100,
    )
    t0 = time.time()
    pre_64_24 = _build_static_precomp(m_base, 64, 100.0, 24, 15.0, 0.0, n_r_bin=48)
    print(f"[{time.strftime('%H:%M:%S')}] Precomp N=64, n_t=24, coionized, n_r_bin=48: {time.time()-t0:.2f}s", flush=True)

    # 1a. Perturbative breakdown sweep — primary (co-ionized H I + He I local depletion)
    n_list = [4.0, 1.0, 0.3, 0.1, 0.03, 0.01, 3e-3, 1e-3, 3e-4, 1e-4]
    breakdown = []
    for n_val in n_list:
        t1 = time.time()
        L_val = eps_bar / n_val
        mm = CosmicDawnModel(
            cosmo, spec, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
            n_tot_cMpc3=n_val, L_mean_erg_s=L_val, f_d=1.0, r_min_cMpc=0.0,
            depletion_mode="coionized", n_z_table=120, n_t_int=100,
        )
        n_real = 3 if n_val >= 1e-2 else 4
        sim, _ = _avg_sims(
            mm, 64, 100.0, 24, 15.0, n_real=n_real, n_bins=12, n_rk4=2,
            base_seed=1000 + int(100 * abs(np.log10(n_val))), pre=pre_64_24, n_r_bin=48,
        )
        th = mm.compute_shot_noise_spectra(np.array(sim["k_cMpc"]), z_obs=15.0, n_t_sub=140, n_r_log=96, n_r_lin=96)
        row = {
            "n_cMpc3": n_val, "L_erg_s": L_val, "n_real": n_real, "sim": sim,
            "th_P_TT": th["P_TT"].tolist(), "th_P_xx": th["P_xx"].tolist(),
            "th_P_Tx": th["P_Tx"].tolist(), "th_r_Tx": th["r_Tx"].tolist(),
            "ratio_TT": (np.array(sim["P_TT_mean"]) / th["P_TT"]).tolist(),
            "ratio_xx": (np.array(sim["P_xx_mean"]) / th["P_xx"]).tolist(),
            "ratio_Tx": (np.array(sim["P_Tx_mean"]) / th["P_Tx"]).tolist(),
        }
        breakdown.append(row)
        print(
            f"  [coion] n={n_val:7.1e}: T={sim['T_mean']:6.1f}/{sim['T_bg_th']:5.1f} "
            f"(sig/T={sim['T_std_mean']/sim['T_mean']:.3f}, Tmax={sim['T_max_mean']:.0f}K, xmax={sim['x_max_mean']:.4f}), "
            f"TT@0.31/1.0=({row['ratio_TT'][5]:.3f},{row['ratio_TT'][9]:.3f}), "
            f"xx@0.31/1.0=({row['ratio_xx'][5]:.3f},{row['ratio_xx'][9]:.3f}) ({time.time()-t1:.1f}s)",
            flush=True,
        )
    val["breakdown_density_sweep"] = breakdown
    save_val(val)

    # 1b. Perturbative breakdown sweep — He I-neutral (H I-only local depletion) sensitivity bracket
    m_base_hi = CosmicDawnModel(
        cosmo, spec, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=1.0, L_mean_erg_s=eps_bar, f_d=1.0, r_min_cMpc=0.0,
        depletion_mode="hi_only", n_z_table=120, n_t_int=100,
    )
    t0h = time.time()
    pre_64_24_hi = _build_static_precomp(m_base_hi, 64, 100.0, 24, 15.0, 0.0, n_r_bin=48)
    print(f"[{time.strftime('%H:%M:%S')}] Precomp N=64, n_t=24, hi_only, n_r_bin=48: {time.time()-t0h:.2f}s", flush=True)
    breakdown_hi = []
    for n_val in n_list:
        t1 = time.time()
        L_val = eps_bar / n_val
        mm = CosmicDawnModel(
            cosmo, spec, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
            n_tot_cMpc3=n_val, L_mean_erg_s=L_val, f_d=1.0, r_min_cMpc=0.0,
            depletion_mode="hi_only", n_z_table=120, n_t_int=100,
        )
        n_real = 3 if n_val >= 1e-2 else 4
        sim, _ = _avg_sims(
            mm, 64, 100.0, 24, 15.0, n_real=n_real, n_bins=12, n_rk4=2,
            base_seed=1000 + int(100 * abs(np.log10(n_val))), pre=pre_64_24_hi, n_r_bin=48,
        )
        th = mm.compute_shot_noise_spectra(np.array(sim["k_cMpc"]), z_obs=15.0, n_t_sub=140, n_r_log=96, n_r_lin=96)
        row = {
            "n_cMpc3": n_val, "L_erg_s": L_val, "n_real": n_real, "sim": sim,
            "th_P_TT": th["P_TT"].tolist(), "th_P_xx": th["P_xx"].tolist(),
            "th_P_Tx": th["P_Tx"].tolist(), "th_r_Tx": th["r_Tx"].tolist(),
            "ratio_TT": (np.array(sim["P_TT_mean"]) / th["P_TT"]).tolist(),
            "ratio_xx": (np.array(sim["P_xx_mean"]) / th["P_xx"]).tolist(),
            "ratio_Tx": (np.array(sim["P_Tx_mean"]) / th["P_Tx"]).tolist(),
        }
        breakdown_hi.append(row)
        print(
            f"  [hi_on] n={n_val:7.1e}: T={sim['T_mean']:6.1f}/{sim['T_bg_th']:5.1f} "
            f"(sig/T={sim['T_std_mean']/sim['T_mean']:.3f}, Tmax={sim['T_max_mean']:.0f}K, xmax={sim['x_max_mean']:.4f}), "
            f"TT@0.31/1.0=({row['ratio_TT'][5]:.3f},{row['ratio_TT'][9]:.3f}), "
            f"xx@0.31/1.0=({row['ratio_xx'][5]:.3f},{row['ratio_xx'][9]:.3f}) ({time.time()-t1:.1f}s)",
            flush=True,
        )
    val["breakdown_density_sweep_hi_only"] = breakdown_hi
    save_val(val)

    # 2. Duty cycle, lognormal L, high-x_e validations
    t1 = time.time()
    m_dc = CosmicDawnModel(
        cosmo, spec, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=5.0, L_mean_erg_s=eps_bar, f_d=0.2, tau_c_s=20.0 * MYR_TO_S, r_min_cMpc=0.0,
        n_z_table=120, n_t_int=100,
    )
    sim_dc, _ = _avg_sims(m_dc, 64, 100.0, 24, 15.0, n_real=4, n_bins=12, n_rk4=2, base_seed=2100, pre=pre_64_24, n_r_bin=48)
    th_dc = m_dc.compute_shot_noise_spectra(np.array(sim_dc["k_cMpc"]), z_obs=15.0, n_t_sub=140, n_r_log=96, n_r_lin=96)
    val["duty_cycle_validation"] = {
        "f_d": 0.2, "tau_c_Myr": 20.0, "n_tot_cMpc3": 5.0, "sim": sim_dc,
        "th_P_TT": th_dc["P_TT"].tolist(), "th_P_xx": th_dc["P_xx"].tolist(),
        "th_P_Tx": th_dc["P_Tx"].tolist(), "th_r_Tx": th_dc["r_Tx"].tolist(),
        "ratio_TT": (np.array(sim_dc["P_TT_mean"]) / th_dc["P_TT"]).tolist(),
        "ratio_xx": (np.array(sim_dc["P_xx_mean"]) / th_dc["P_xx"]).tolist(),
    }
    print(f"  Duty cycle (f_d=0.2, 20 Myr): TT@0.31={val['duty_cycle_validation']['ratio_TT'][5]:.3f}, rTx sim={sim_dc['r_Tx_mean'][5]:.5f} th={th_dc['r_Tx'][5]:.5f} ({time.time()-t1:.1f}s)", flush=True)

    m_ln = CosmicDawnModel(
        cosmo, spec, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=4.0, L_mean_erg_s=eps_bar / 4.0, L_rel_var=3.0, f_d=1.0, r_min_cMpc=0.0,
        n_z_table=120, n_t_int=100,
    )
    sim_ln, _ = _avg_sims(m_ln, 64, 100.0, 24, 15.0, n_real=4, n_bins=12, n_rk4=2, base_seed=2200, L_dist="lognormal", L_rel_var=3.0, pre=pre_64_24, n_r_bin=48)
    th_ln = m_ln.compute_shot_noise_spectra(np.array(sim_ln["k_cMpc"]), z_obs=15.0, n_t_sub=140, n_r_log=96, n_r_lin=96)
    val["lognormal_L_validation"] = {
        "L_rel_var": 3.0, "n_tot_cMpc3": 4.0, "sim": sim_ln,
        "th_P_TT": th_ln["P_TT"].tolist(), "th_P_xx": th_ln["P_xx"].tolist(),
        "ratio_TT": (np.array(sim_ln["P_TT_mean"]) / th_ln["P_TT"]).tolist(),
        "ratio_xx": (np.array(sim_ln["P_xx_mean"]) / th_ln["P_xx"]).tolist(),
    }
    print(f"  Lognormal L (Var/mean^2=3): TT@0.31={val['lognormal_L_validation']['ratio_TT'][5]:.3f}, xx@0.31={val['lognormal_L_validation']['ratio_xx'][5]:.3f}", flush=True)

    m_hx = CosmicDawnModel(
        cosmo, spec, z_on=35.0, z_min=11.5, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=1.0, L_mean_erg_s=1.0e40, f_d=1.0, r_min_cMpc=0.0,
        depletion_mode="coionized", n_z_table=140, n_t_int=120,
    )
    pre_hx = _build_static_precomp(m_hx, 64, 100.0, 24, 12.0, 0.0, n_r_bin=48)
    sim_hx, _ = _avg_sims(m_hx, 64, 100.0, 24, 12.0, n_real=2, n_bins=12, n_rk4=2, base_seed=2300, pre=pre_hx, n_r_bin=48)
    th_hx = m_hx.compute_shot_noise_spectra(np.array(sim_hx["k_cMpc"]), z_obs=12.0, n_t_sub=160, n_r_log=96, n_r_lin=96)
    val["high_xe_validation"] = {
        "depletion_mode": "coionized", "n_tot_cMpc3": 1.0, "L_mean_erg_s": 1.0e40, "z_obs": 12.0, "sim": sim_hx,
        "th_P_TT": th_hx["P_TT"].tolist(), "th_P_xx": th_hx["P_xx"].tolist(), "th_r_Tx": th_hx["r_Tx"].tolist(),
        "ratio_TT": (np.array(sim_hx["P_TT_mean"]) / th_hx["P_TT"]).tolist(),
        "ratio_xx": (np.array(sim_hx["P_xx_mean"]) / th_hx["P_xx"]).tolist(),
    }
    print(f"  High-xe z=12 coion (x={sim_hx['x_mean']:.4f}): TT@0.31/0.56/1.0=({val['high_xe_validation']['ratio_TT'][5]:.3f},{val['high_xe_validation']['ratio_TT'][7]:.3f},{val['high_xe_validation']['ratio_TT'][9]:.3f}), "
          f"xx=({val['high_xe_validation']['ratio_xx'][5]:.3f},{val['high_xe_validation']['ratio_xx'][7]:.3f},{val['high_xe_validation']['ratio_xx'][9]:.3f})", flush=True)

    # Also validate H I-only at x_e=0.13 and BOTH coionized/hi_only/none at x_e=0.44 (linear dense regime n=100, N=32, n_t=48)!
    m_hx_hi = CosmicDawnModel(
        cosmo, spec, z_on=35.0, z_min=11.5, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=1.0, L_mean_erg_s=1.0e40, f_d=1.0, r_min_cMpc=0.0,
        depletion_mode="hi_only", n_z_table=140, n_t_int=120,
    )
    pre_hx_hi = _build_static_precomp(m_hx_hi, 64, 100.0, 24, 12.0, 0.0, n_r_bin=48)
    sim_hx_hi, _ = _avg_sims(m_hx_hi, 64, 100.0, 24, 12.0, n_real=2, n_bins=12, n_rk4=2, base_seed=2300, pre=pre_hx_hi, n_r_bin=48)
    th_hx_hi = m_hx_hi.compute_shot_noise_spectra(np.array(sim_hx_hi["k_cMpc"]), z_obs=12.0, n_t_sub=160, n_r_log=96, n_r_lin=96)
    val["high_xe_validation_hi_only"] = {
        "depletion_mode": "hi_only", "n_tot_cMpc3": 1.0, "L_mean_erg_s": 1.0e40, "z_obs": 12.0, "sim": sim_hx_hi,
        "th_P_TT": th_hx_hi["P_TT"].tolist(), "th_P_xx": th_hx_hi["P_xx"].tolist(), "th_r_Tx": th_hx_hi["r_Tx"].tolist(),
        "ratio_TT": (np.array(sim_hx_hi["P_TT_mean"]) / th_hx_hi["P_TT"]).tolist(),
        "ratio_xx": (np.array(sim_hx_hi["P_xx_mean"]) / th_hx_hi["P_xx"]).tolist(),
    }
    print(f"  High-xe z=12 hi_only (x={sim_hx_hi['x_mean']:.4f}): TT@0.31/0.56/1.0=({val['high_xe_validation_hi_only']['ratio_TT'][5]:.3f},{val['high_xe_validation_hi_only']['ratio_TT'][7]:.3f},{val['high_xe_validation_hi_only']['ratio_TT'][9]:.3f})", flush=True)

    spec_euv = XRaySpectrum(E_min=50.0, E_max=500.0, alpha_x=2.5, n_E=64)
    val_044 = {}
    for dmode in ["coionized", "hi_only", "none"]:
        m044 = CosmicDawnModel(
            cosmo, spec_euv, z_on=35.0, z_min=11.5, T_k_init=T35, x_e_init=x35,
            n_tot_cMpc3=100.0, L_mean_erg_s=3.0e38, f_d=1.0, r_min_cMpc=0.0,
            depletion_mode=dmode, include_collisional=True, n_z_table=140, n_t_int=120,
        )
        pre044 = _build_static_precomp(m044, 32, 100.0, 48, 12.0, 0.0, n_r_bin=48)
        sim044, _ = _avg_sims(m044, 32, 100.0, 48, 12.0, n_real=4, n_bins=8, n_rk4=2, base_seed=2400, pre=pre044, n_r_bin=48)
        th044 = m044.compute_shot_noise_spectra(np.array(sim044["k_cMpc"]), z_obs=12.0, n_t_sub=180, n_r_log=96, n_r_lin=96)
        val_044[dmode] = {
            "sim": sim044, "th_P_TT": th044["P_TT"].tolist(), "th_P_xx": th044["P_xx"].tolist(),
            "ratio_TT": (np.array(sim044["P_TT_mean"]) / th044["P_TT"]).tolist(),
            "ratio_xx": (np.array(sim044["P_xx_mean"]) / th044["P_xx"]).tolist(),
        }
        print(f"  Soft EUV+X x_e=0.42 3D static check ({dmode:9s}, N=32, n_t=48, 4 reals): T={sim044['T_mean']:.0f}/{th044['T_bg']:.0f}, x={sim044['x_mean']:.4f}/{th044['x_bg']:.4f}, "
              f"TT/own@k0.31={val_044[dmode]['ratio_TT'][4]:.4f}, xx/own={val_044[dmode]['ratio_xx'][4]:.4f}", flush=True)
    # Also directly validate telegraph decorrelation r_Tx ~ 0.30 at z=12, x_e=0.42 in 3D (N=32, L=30 cMpc, n_tot=10, f_d=0.1, tau_c=10 Myr)!
    m042_dc = CosmicDawnModel(
        cosmo, spec_euv, z_on=35.0, z_min=11.5, T_k_init=T35, x_e_init=x35,
        n_tot_cMpc3=10.0, L_mean_erg_s=3.0e40, f_d=0.1, tau_c_s=10.0 * MYR_TO_S, r_min_cMpc=0.0,
        depletion_mode="coionized", include_collisional=True, n_z_table=140, n_t_int=120,
    )
    pre042_dc = _build_static_precomp(m042_dc, 32, 30.0, 64, 12.0, 0.0, n_r_bin=48)
    sim042_dc, _ = _avg_sims(m042_dc, 32, 30.0, 64, 12.0, n_real=4, n_bins=8, n_rk4=2, base_seed=2450, pre=pre042_dc, n_r_bin=48)
    th042_dc = m042_dc.compute_shot_noise_spectra(np.array(sim042_dc["k_cMpc"]), z_obs=12.0, n_t_sub=180, n_r_log=96, n_r_lin=96)
    val_044["coionized_telegraph_3d_check"] = {
        "N": 32, "L_box": 30.0, "n_t": 64, "n_tot_cMpc3": 10.0, "f_d": 0.1, "tau_c_Myr": 10.0,
        "sim": sim042_dc, "th_P_TT": th042_dc["P_TT"].tolist(), "th_P_xx": th042_dc["P_xx"].tolist(),
        "th_r_Tx": th042_dc["r_Tx"].tolist(),
        "ratio_TT": (np.array(sim042_dc["P_TT_mean"]) / th042_dc["P_TT"]).tolist(),
        "ratio_xx": (np.array(sim042_dc["P_xx_mean"]) / th042_dc["P_xx"]).tolist(),
    }
    print(f"  Soft EUV+X x_e=0.42 3D TELEGRAPH check (coion, N=32, L=30, n_t=64, 4 reals): "
          f"TT/th@k~1={val_044['coionized_telegraph_3d_check']['ratio_TT'][4]:.3f}, "
          f"rTx sim={sim042_dc['r_Tx_mean'][4]:.4f} vs th={th042_dc['r_Tx'][4]:.4f}", flush=True)
    val["high_xe_044_linear_3d_check"] = val_044
    save_val(val)

    # 3. Direct real-space P2G (ZERO FFTs, ZERO j_0!) — run BEFORE N=256 so it's safely checkpointed!
    T20, x20 = float(unh.sol(20.0)[0]), float(unh.sol(20.0)[1])
    m_dir = CosmicDawnModel(
        cosmo, spec, z_on=20.0, z_min=17.5, T_k_init=T20, x_e_init=x20,
        n_tot_cMpc3=3.0e-4, L_mean_erg_s=3.0e41, f_d=1.0, r_min_cMpc=3.0,
        n_z_table=100, n_t_int=80,
    )
    t_d0 = time.time()
    pTT_d, pxx_d, pTx_d, Tm_d, xm_d = [], [], [], [], []
    for s in range(3):
        pkd = run_direct_realspace_simulation(
            m_dir, N=28, L_box_cMpc=100.0, n_t=14, z_obs=18.0, r_min_cMpc=3.0,
            n_img=1, seed=4000 + s, n_bins=8, n_rk4_sub=2,
        )
        pTT_d.append(pkd["P_TT"]); pxx_d.append(pkd["P_xx"]); pTx_d.append(pkd["P_Tx"])
        Tm_d.append(pkd["T_mean"]); xm_d.append(pkd["x_mean"])
    k_d = pkd["k_cMpc"]
    th_d = m_dir.compute_shot_noise_spectra(k_d, z_obs=18.0, n_t_sub=120, n_r_log=96, n_r_lin=96)
    val["direct_realspace_p2g"] = {
        "N": 28, "L_box": 100.0, "z_on": 20.0, "z_obs": 18.0, "r_min_cMpc": 3.0, "n_real": 3,
        "wall_s": round(time.time() - t_d0, 2),
        "k_cMpc": k_d.tolist(),
        "T_mean": float(np.mean(Tm_d)), "T_bg_th": th_d["T_bg"],
        "x_mean": float(np.mean(xm_d)), "x_bg_th": th_d["x_bg"],
        "P_TT_mean": np.mean(pTT_d, 0).tolist(),
        "P_xx_mean": np.mean(pxx_d, 0).tolist(),
        "P_Tx_mean": np.mean(pTx_d, 0).tolist(),
        "th_P_TT": th_d["P_TT"].tolist(),
        "th_P_xx": th_d["P_xx"].tolist(),
        "th_P_Tx": th_d["P_Tx"].tolist(),
        "ratio_TT": (np.mean(pTT_d, 0) / th_d["P_TT"]).tolist(),
        "ratio_xx": (np.mean(pxx_d, 0) / th_d["P_xx"]).tolist(),
    }
    print(f"  Direct P2G (3 reals, {val['direct_realspace_p2g']['wall_s']}s): T={val['direct_realspace_p2g']['T_mean']:.2f}/{th_d['T_bg']:.2f}, TT/th[:4]={np.round(val['direct_realspace_p2g']['ratio_TT'][:4], 3)}", flush=True)
    save_val(val)

    # 4. Convergence table (n_t, L_box, n_rk4, then N=64 -> 128 -> 256!)
    conv_rows = []
    # n_t convergence (N=64, L=100, 2 reals)
    for nt_c in [24, 48, 96]:
        tc0 = time.time()
        pre_c = pre_64_24 if nt_c == 24 else _build_static_precomp(m_base, 64, 100.0, nt_c, 15.0, 0.0, n_r_bin=48)
        sim_c, _ = _avg_sims(m_base, 64, 100.0, nt_c, 15.0, n_real=2, n_bins=12, n_rk4=2, base_seed=3000, pre=pre_c, n_r_bin=48)
        th_c = m_base.compute_shot_noise_spectra(np.array(sim_c["k_cMpc"]), z_obs=15.0, n_t_sub=160, n_r_log=96, n_r_lin=96)
        ks = np.array(sim_c["k_cMpc"])
        rTT = np.array(sim_c["P_TT_mean"]) / th_c["P_TT"]
        rxx = np.array(sim_c["P_xx_mean"]) / th_c["P_xx"]
        rec = {
            "sweep": "n_t", "N": 64, "L": 100.0, "n_t": nt_c, "n_rk4": 2, "n_real": 2,
            "wall_s": round(time.time() - tc0, 2), "T_mean": sim_c["T_mean"], "x_mean": sim_c["x_mean"],
            "ratio_TT_k024": float(np.interp(0.24, ks, rTT)), "ratio_TT_k056": float(np.interp(0.56, ks, rTT)), "ratio_TT_k100": float(np.interp(1.00, ks, rTT)),
            "ratio_xx_k024": float(np.interp(0.24, ks, rxx)), "ratio_xx_k056": float(np.interp(0.56, ks, rxx)), "ratio_xx_k100": float(np.interp(1.00, ks, rxx)),
        }
        conv_rows.append(rec)
        print(f"  Conv n_t={nt_c:2d}: TT@0.56={rec['ratio_TT_k056']:.4f}, xx@0.56={rec['ratio_xx_k056']:.4f}, T={rec['T_mean']:.3f} ({rec['wall_s']}s)", flush=True)

    # RK4 substep convergence
    for nrk in [1, 2, 4]:
        sim_c, _ = _avg_sims(m_base, 64, 100.0, 24, 15.0, n_real=2, n_bins=12, n_rk4=nrk, base_seed=3000, pre=pre_64_24, n_r_bin=48)
        th_c = m_base.compute_shot_noise_spectra(np.array(sim_c["k_cMpc"]), z_obs=15.0, n_t_sub=160, n_r_log=96, n_r_lin=96)
        ks = np.array(sim_c["k_cMpc"])
        rTT = np.array(sim_c["P_TT_mean"]) / th_c["P_TT"]
        rxx = np.array(sim_c["P_xx_mean"]) / th_c["P_xx"]
        conv_rows.append({
            "sweep": "n_rk4", "N": 64, "L": 100.0, "n_t": 24, "n_rk4": nrk, "n_real": 2,
            "T_mean": sim_c["T_mean"], "x_mean": sim_c["x_mean"],
            "ratio_TT_k024": float(np.interp(0.24, ks, rTT)), "ratio_TT_k056": float(np.interp(0.56, ks, rTT)), "ratio_TT_k100": float(np.interp(1.00, ks, rTT)),
            "ratio_xx_k024": float(np.interp(0.24, ks, rxx)), "ratio_xx_k056": float(np.interp(0.56, ks, rxx)), "ratio_xx_k100": float(np.interp(1.00, ks, rxx)),
        })

    # Box size L convergence (N=64 for L=50, 100; N=128 for L=200)
    for L_c, N_c, nr in [(50.0, 64, 4), (100.0, 64, 2), (200.0, 128, 1)]:
        tc0 = time.time()
        pre_c = pre_64_24 if (L_c == 100.0 and N_c == 64) else _build_static_precomp(m_base, N_c, L_c, 24, 15.0, 0.0, n_r_bin=48)
        sim_c, _ = _avg_sims(m_base, N_c, L_c, 24, 15.0, n_real=nr, n_bins=12, n_rk4=2, base_seed=3100, pre=pre_c, n_r_bin=48)
        th_c = m_base.compute_shot_noise_spectra(np.array(sim_c["k_cMpc"]), z_obs=15.0, n_t_sub=160, n_r_log=96, n_r_lin=96)
        ks = np.array(sim_c["k_cMpc"])
        rTT = np.array(sim_c["P_TT_mean"]) / th_c["P_TT"]
        rxx = np.array(sim_c["P_xx_mean"]) / th_c["P_xx"]
        rec = {
            "sweep": "L_box", "N": N_c, "L": L_c, "n_t": 24, "n_rk4": 2, "n_real": nr,
            "wall_s": round(time.time() - tc0, 2), "T_mean": sim_c["T_mean"], "x_mean": sim_c["x_mean"],
            "ratio_TT_k024": float(np.interp(0.24, ks, rTT)), "ratio_TT_k056": float(np.interp(0.56, ks, rTT)), "ratio_TT_k100": float(np.interp(1.00, ks, rTT)),
            "ratio_xx_k024": float(np.interp(0.24, ks, rxx)), "ratio_xx_k056": float(np.interp(0.56, ks, rxx)), "ratio_xx_k100": float(np.interp(1.00, ks, rxx)),
        }
        conv_rows.append(rec)
        print(f"  Conv L={L_c:5.0f} (N={N_c}): TT@0.56={rec['ratio_TT_k056']:.4f}, xx@0.56={rec['ratio_xx_k056']:.4f} ({rec['wall_s']}s)", flush=True)

    # Grid N convergence: N=64 -> 128 first (then N=256 after breakdown resolution checks!)
    for N_c, nr, uf32 in [(64, 2, False), (128, 1, False)]:
        tc0 = time.time()
        pre_c = pre_64_24 if N_c == 64 else _build_static_precomp(m_base, N_c, 100.0, 24, 15.0, 0.0, n_r_bin=48)
        sim_c, _ = _avg_sims(m_base, N_c, 100.0, 24, 15.0, n_real=nr, n_bins=12, n_rk4=2, base_seed=3000, use_f32=uf32, pre=pre_c, n_r_bin=48)
        th_c = m_base.compute_shot_noise_spectra(np.array(sim_c["k_cMpc"]), z_obs=15.0, n_t_sub=160, n_r_log=96, n_r_lin=96)
        ks = np.array(sim_c["k_cMpc"])
        rTT = np.array(sim_c["P_TT_mean"]) / th_c["P_TT"]
        rxx = np.array(sim_c["P_xx_mean"]) / th_c["P_xx"]
        rec = {
            "sweep": "N", "N": N_c, "L": 100.0, "n_t": 24, "n_rk4": 2, "n_real": nr,
            "wall_s": round(time.time() - tc0, 2), "T_mean": sim_c["T_mean"], "x_mean": sim_c["x_mean"],
            "ratio_TT_k024": float(np.interp(0.24, ks, rTT)), "ratio_TT_k056": float(np.interp(0.56, ks, rTT)), "ratio_TT_k100": float(np.interp(1.00, ks, rTT)),
            "ratio_xx_k024": float(np.interp(0.24, ks, rxx)), "ratio_xx_k056": float(np.interp(0.56, ks, rxx)), "ratio_xx_k100": float(np.interp(1.00, ks, rxx)),
        }
        conv_rows.append(rec)
        print(f"  Conv N={N_c:3d}: TT@0.56={rec['ratio_TT_k056']:.4f}, xx@0.56={rec['ratio_xx_k056']:.4f}, T={rec['T_mean']:.3f} ({rec['wall_s']}s)", flush=True)
        val["convergence_table"] = conv_rows
        save_val(val)

    val["delta_tau_check"] = run_delta_tau_check(cosmo, spec, T35, x35)
    # Time-step (n_t=48) and cell-resolution (N=128, dx=0.78 cMpc) breakdown sensitivity checks
    res_dt: dict = {"n_1e4_nt48": {}, "N128_breakdown_coionized": {}}
    for dmode in ["coionized", "hi_only"]:
        t1 = time.time()
        mm = CosmicDawnModel(cosmo, spec, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
                             n_tot_cMpc3=1.0e-4, L_mean_erg_s=eps_bar / 1.0e-4, f_d=1.0, r_min_cMpc=0.0,
                             depletion_mode=dmode, n_z_table=120, n_t_int=100)
        pre48 = _build_static_precomp(mm, 64, 100.0, 48, 15.0, 0.0, n_r_bin=48)
        sim48, _ = _avg_sims(mm, 64, 100.0, 48, 15.0, n_real=4, n_bins=12, n_rk4=2, base_seed=1400, pre=pre48, n_r_bin=48)
        th48 = mm.compute_shot_noise_spectra(np.array(sim48["k_cMpc"]), z_obs=15.0, n_t_sub=140, n_r_log=96, n_r_lin=96)
        rTT48 = (np.array(sim48["P_TT_mean"]) / th48["P_TT"]).tolist()
        rxx48 = (np.array(sim48["P_xx_mean"]) / th48["P_xx"]).tolist()
        res_dt["n_1e4_nt48"][dmode] = {
            "N": 64, "n_t": 48, "n_real": 4, "wall_s": round(time.time() - t1, 1),
            "T_mean": sim48["T_mean"], "T_max_mean": sim48["T_max_mean"], "x_max_mean": sim48["x_max_mean"],
            "sigT_over_T": sim48["T_std_mean"] / sim48["T_mean"],
            "k_cMpc": sim48["k_cMpc"], "ratio_TT": rTT48, "ratio_xx": rxx48,
            "TT_k031": rTT48[5], "xx_k031": rxx48[5], "TT_k100": rTT48[9], "xx_k100": rxx48[9],
        }
        print(f"  n=1e-4 n_t=48 ({dmode:9s}): T={sim48['T_mean']:.1f}K, Tmax={sim48['T_max_mean']:.0f}K, xmax={sim48['x_max_mean']:.4f}, "
              f"TT@0.31/1.0=({rTT48[5]:.3f},{rTT48[9]:.3f}), xx=({rxx48[5]:.3f},{rxx48[9]:.3f}) ({time.time()-t1:.1f}s)", flush=True)
    pre128_bd = _build_static_precomp(m_base, 128, 100.0, 24, 15.0, 0.0, n_r_bin=48)
    for n_v, tag in [(3.0e-2, "n3e-2"), (1.0e-4, "n1e-4")]:
        t1 = time.time()
        mm = CosmicDawnModel(cosmo, spec, z_on=35.0, z_min=14.0, T_k_init=T35, x_e_init=x35,
                             n_tot_cMpc3=n_v, L_mean_erg_s=eps_bar / n_v, f_d=1.0, r_min_cMpc=0.0,
                             depletion_mode="coionized", n_z_table=120, n_t_int=100)
        sim128, _ = _avg_sims(mm, 128, 100.0, 24, 15.0, n_real=2, n_bins=12, n_rk4=2,
                              base_seed=1000 + int(100 * abs(np.log10(n_v))), pre=pre128_bd, n_r_bin=48)
        ks128 = np.array(sim128["k_cMpc"])
        th128 = mm.compute_shot_noise_spectra(ks128, z_obs=15.0, n_t_sub=140, n_r_log=96, n_r_lin=96)
        rTT128 = np.array(sim128["P_TT_mean"]) / th128["P_TT"]
        rxx128 = np.array(sim128["P_xx_mean"]) / th128["P_xx"]
        res_dt["N128_breakdown_coionized"][tag] = {
            "n_cMpc3": n_v, "N": 128, "dx_cMpc": 100.0 / 128.0, "n_t": 24, "n_real": 2,
            "wall_s": round(time.time() - t1, 1), "T_mean": sim128["T_mean"], "T_max_mean": sim128["T_max_mean"],
            "x_max_mean": sim128["x_max_mean"],
            "sigT_over_T": sim128["T_std_mean"] / sim128["T_mean"], "sigx_over_x": sim128["x_std_mean"] / sim128["x_mean"],
            "TT_k031": float(np.interp(0.311, ks128, rTT128)), "xx_k031": float(np.interp(0.311, ks128, rxx128)),
            "TT_k100": float(np.interp(1.000, ks128, rTT128)), "xx_k100": float(np.interp(1.000, ks128, rxx128)),
            "k_cMpc": ks128.tolist(), "ratio_TT": rTT128.tolist(), "ratio_xx": rxx128.tolist(),
        }
        print(f"  N=128 {tag}: T={sim128['T_mean']:.1f}K, Tmax={sim128['T_max_mean']:.0f}K, xmax={sim128['x_max_mean']:.4f}, "
              f"TT@0.31/1.0=({res_dt['N128_breakdown_coionized'][tag]['TT_k031']:.3f},{res_dt['N128_breakdown_coionized'][tag]['TT_k100']:.3f}), "
              f"xx=({res_dt['N128_breakdown_coionized'][tag]['xx_k031']:.3f},{res_dt['N128_breakdown_coionized'][tag]['xx_k100']:.3f}) ({time.time()-t1:.1f}s)", flush=True)
    val["breakdown_resolution_and_dt_check"] = res_dt
    save_val(val)

    # Finally run N=256 grid convergence check (checkpointing figures before and after!)
    th_sum = json.load(open(os.path.join(HERE, "results_theory.json")))
    npz = np.load(os.path.join(HERE, "results_theory.npz"))
    k_grid = npz["k_grid"]
    spectra_z = {}
    for zv in [25, 20, 15, 12, 10]:
        spectra_z[f"z{zv}"] = {
            "P_TT": npz[f"P_TT_z{zv}"], "P_xx": npz[f"P_xx_z{zv}"],
            "P_Tx": npz[f"P_Tx_z{zv}"], "r_Tx": npz[f"r_Tx_z{zv}"],
            "T_bg": th_sum["bg_checkpoints"][f"z{zv}"]["T_bg"],
            "x_bg": th_sum["bg_checkpoints"][f"z{zv}"]["x_bg"],
        }
    make_figures(th_sum, spectra_z, k_grid, None, npz["zp_prop"], npz["G_10_zp"], None, None, val)

    tc0 = time.time()
    pre_256 = _build_static_precomp(m_base, 256, 100.0, 24, 15.0, 0.0, n_r_bin=48)
    sim_256, _ = _avg_sims(m_base, 256, 100.0, 24, 15.0, n_real=1, n_bins=12, n_rk4=2, base_seed=3000, use_f32=True, pre=pre_256, n_r_bin=48)
    th_256 = m_base.compute_shot_noise_spectra(np.array(sim_256["k_cMpc"]), z_obs=15.0, n_t_sub=160, n_r_log=96, n_r_lin=96)
    ks256 = np.array(sim_256["k_cMpc"])
    rTT256 = np.array(sim_256["P_TT_mean"]) / th_256["P_TT"]
    rxx256 = np.array(sim_256["P_xx_mean"]) / th_256["P_xx"]
    rec256 = {
        "sweep": "N", "N": 256, "L": 100.0, "n_t": 24, "n_rk4": 2, "n_real": 1,
        "wall_s": round(time.time() - tc0, 2), "T_mean": sim_256["T_mean"], "x_mean": sim_256["x_mean"],
        "ratio_TT_k024": float(np.interp(0.24, ks256, rTT256)), "ratio_TT_k056": float(np.interp(0.56, ks256, rTT256)), "ratio_TT_k100": float(np.interp(1.00, ks256, rTT256)),
        "ratio_xx_k024": float(np.interp(0.24, ks256, rxx256)), "ratio_xx_k056": float(np.interp(0.56, ks256, rxx256)), "ratio_xx_k100": float(np.interp(1.00, ks256, rxx256)),
    }
    conv_rows.append(rec256)
    print(f"  Conv N=256: TT@0.56={rec256['ratio_TT_k056']:.4f}, xx@0.56={rec256['ratio_xx_k056']:.4f}, T={rec256['T_mean']:.3f} ({rec256['wall_s']}s)", flush=True)
    val["convergence_table"] = conv_rows
    save_val(val)

    # 5. Regenerate all 4 figures with N=256 included
    make_figures(th_sum, spectra_z, k_grid, None, npz["zp_prop"], npz["G_10_zp"], None, None, val)
    print(f"\nFAST VALIDATION + FIGURES DONE in {(time.time() - t_start)/60.0:.2f} min.", flush=True)


if __name__ == "__main__":
    main()
