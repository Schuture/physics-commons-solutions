#!/usr/bin/env python3
"""Master reproducible simulation, verification, convergence, and plotting suite for PC-012739.

Run command (single CPU thread, <3 GB RAM, no /tmp writes):
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  TMPDIR=.tmp \
  python3 submission/PC-012739/run_all.py
"""
import json
import math
import os
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
DATA_DIR = os.path.join(HERE, "data")
FIG_DIR = os.path.join(HERE, "figs")
os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(FIG_DIR, exist_ok=True)

from params import (
    Q_E, EPS_0, N_A, NM, UM, HR, MA_CM2, S_CM, CM2_S, CM3_INV,
    Params, default_params
)
from model1d_electronic import (
    solve_si_dd_1d, mott_schottky_analytical, solve_coupled_operating_point,
    solve_voc, chi_from_catalyst, build_ox_mesh, oxide_area_resistance,
    oxide_conductivity_from_Nd, oer_overpotential
)
from model1d_transient import (
    run_transient_1d, analytic_passivation_ode, bikerman_stefan_lambda,
    dissolution_velocity, _interface_bc_c_minus
)
from model2d_pinhole import (
    solve_pinhole_resistance_2d, pinhole_local_oh_concentration,
    solve_pinhole_shunted_jv, solve_pinhole_voc, multilayer_vs_single_analysis
)


def _jround(obj):
    if isinstance(obj, dict):
        return {k: _jround(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jround(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return _jround(obj.tolist())
    if isinstance(obj, (np.floating, float)):
        if math.isnan(obj):
            return "nan"
        if math.isinf(obj):
            return "inf" if obj > 0 else "-inf"
        return float(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    return obj


def save_json(name, payload):
    path = os.path.join(DATA_DIR, name)
    with open(path, "w") as f:
        json.dump(_jround(payload), f, indent=2)
    print(f"  saved {path}")


# ==============================================================================
# 1. VERIFICATION SUITE & CONVERGENCE TABLES (+ ONE REFINEMENT BEYOND)
# ==============================================================================
def run_verification_and_convergence():
    print("\n[1/7] Verification suite & convergence tables...")
    p = default_params()
    out = {}

    # 1a. Mott-Schottky analytical benchmark (dark reverse/forward bias)
    ms_rows = []
    for Vd in [-1.5, -1.0, -0.5, 0.0, 0.2]:
        si = solve_si_dd_1d(Vd, p.Phi_B0, p, N_si=200, use_generation=False)
        ms = mott_schottky_analytical(si["psi_bi0"] - Vd, p)
        rel_E = abs(si["E_s"] - ms["E_s"]) / ms["E_s"]
        ms_rows.append({
            "V_d_V": Vd, "E_s_DD_Vm": si["E_s"], "E_s_MS_Vm": ms["E_s"],
            "rel_err_E_s": rel_E, "J_cons_err": si["J_cons_err"],
            "iters": si["iters"], "converged": si["converged"],
        })
    out["mott_schottky"] = ms_rows

    # 1b. Mesh & domain-size convergence for 1D Si drift-diffusion (one refinement beyond N_si=160)
    xi_c = build_ox_mesh(41)
    Nd_c = np.full_like(xi_c, p.N_d0)
    rho0 = np.zeros_like(xi_c)
    si_conv = []
    for N_si in [80, 160, 320, 640]:
        si = solve_si_dd_1d(0.0, p.Phi_B0, p, N_si=N_si, use_generation=True)
        op = solve_coupled_operating_point(0.0, 50 * NM, xi_c, Nd_c, rho0, p, N_si=N_si, use_full_dd=True)
        si_conv.append({
            "N_si": N_si, "E_s_Vm": si["E_s"], "J_sc_mA_cm2": si["J"] / MA_CM2,
            "J_op_50nm_mA_cm2": op["J"] / MA_CM2, "V_ph_50nm_V": op["V_ph"],
            "J_cons_err": si["J_cons_err"],
        })
    ref_E = si_conv[-1]["E_s_Vm"]
    ref_J = si_conv[-1]["J_op_50nm_mA_cm2"]
    for row in si_conv:
        row["rel_err_E_s_vs_finest"] = abs(row["E_s_Vm"] - ref_E) / ref_E
        row["rel_err_J_vs_finest"] = abs(row["J_op_50nm_mA_cm2"] - ref_J) / ref_J
    out["si_mesh_convergence"] = si_conv

    # Domain size independence L_si
    dom_conv = []
    for L_si_um in [5.0, 10.0, 20.0, 40.0]:
        pd = p.with_updates(L_si=L_si_um * UM)
        si = solve_si_dd_1d(0.0, pd.Phi_B0, pd, N_si=200, use_generation=True)
        dom_conv.append({
            "L_si_um": L_si_um, "E_s_Vm": si["E_s"], "J_sc_mA_cm2": si["J"] / MA_CM2,
            "J_cons_err": si["J_cons_err"],
        })
    out["si_domain_convergence"] = dom_conv

    # 1c. Exact full DD vs analytical Mott-Schottky/Schottky across L = 1..143 nm
    dd_vs_ms = []
    for L_nm in [1, 2, 5, 10, 25, 50, 100, 143]:
        op_dd = solve_coupled_operating_point(0.0, L_nm * NM, xi_c, Nd_c, rho0, p, N_si=160, use_full_dd=True)
        op_ms = solve_coupled_operating_point(0.0, L_nm * NM, xi_c, Nd_c, rho0, p, use_full_dd=False)
        dd_vs_ms.append({
            "L_nm": L_nm,
            "J_DD_mA_cm2": op_dd["J"] / MA_CM2, "J_MS_mA_cm2": op_ms["J"] / MA_CM2,
            "rel_diff_J": abs(op_dd["J"] - op_ms["J"]) / max(abs(op_dd["J"]), 1.0),
            "Phi_B_DD_eV": op_dd["Phi_B_eff"], "Phi_B_MS_eV": op_ms["Phi_B_eff"],
            "dpsi_ox_DD_V": op_dd["ox"]["dpsi_ox"],
        })
    out["dd_vs_ms_thickness"] = dd_vs_ms

    # 1d. Exact Stefan linear shrinking-film benchmark (no ions/passivation)
    ps = p.with_updates(L_0=100 * NM, D_ion=0.0, k_pass=0.0, v_diss0=0.2 * NM / HR, f_Cl=0.0, alpha_diss=0.0)
    rs = run_transient_1d(200 * HR, 100.0, ps, N_ox=41, dt_max=2 * HR, passivate_reaction=False)
    L_exact = ps.L_0 - ps.v_diss0 * rs["t"]
    stefan_err = float(np.max(np.abs(rs["L"] - L_exact)) / ps.L_0)
    out["stefan_moving_boundary"] = {
        "max_rel_err_L": stefan_err, "L_final_num_nm": float(rs["L"][-1] * 1e9),
        "L_final_exact_nm": float(L_exact[-1] * 1e9),
    }

    # 1e. Exact 1D transient N_ox and dt_max convergence evaluated MID-PASSIVATION (t=25h, pass~0.55)
    # (+ one refinement beyond N_ox=121, dt_max=2.5h)
    pt = p.with_updates(L_0=100 * NM, V_app=0.30, D_ion=1e-21, k_pass=1e-26,
                        v_diss0=0.05 * NM / HR, sigma_p_ratio=1e-2, buried_junction=True)
    nox_conv = []
    for N_ox in [31, 61, 121, 241, 481]:
        r = run_transient_1d(60 * HR, 20.0, pt, N_ox=N_ox, dt_max=1.5 * HR,
                             growth_factor=1.03, screening_mode="miec")
        nox_conv.append({
            "N_ox": N_ox, "steps": r["steps"],
            "J_10h_mA_cm2": float(np.interp(10 * HR, r["t"], r["J"]) / MA_CM2),
            "J_25h_mA_cm2": float(np.interp(25 * HR, r["t"], r["J"]) / MA_CM2),
            "J_50h_mA_cm2": float(np.interp(50 * HR, r["t"], r["J"]) / MA_CM2),
            "pass_25h": float(np.interp(25 * HR, r["t"], r["pass_frac"])),
            "pass_50h": float(np.interp(50 * HR, r["t"], r["pass_frac"])),
            "t_pass_50_h": r["t_pass_50"] / HR if r["t_pass_50"] else None,
        })
    ref_j25 = nox_conv[-1]["J_25h_mA_cm2"]
    ref_p25 = nox_conv[-1]["pass_25h"]
    for row in nox_conv:
        row["rel_err_J25_vs_finest"] = abs(row["J_25h_mA_cm2"] - ref_j25) / ref_j25
        row["abs_err_pass25_vs_finest"] = abs(row["pass_25h"] - ref_p25)
    out["transient_N_ox_convergence"] = nox_conv

    dt_conv = []
    for dt_max_h in [10.0, 5.0, 2.5, 1.0, 0.5]:
        r = run_transient_1d(60 * HR, min(20.0, dt_max_h * HR * 0.05), pt,
                             N_ox=121, dt_max=dt_max_h * HR, growth_factor=1.04, screening_mode="miec")
        dt_conv.append({
            "dt_max_h": dt_max_h, "steps": r["steps"],
            "J_10h_mA_cm2": float(np.interp(10 * HR, r["t"], r["J"]) / MA_CM2),
            "J_25h_mA_cm2": float(np.interp(25 * HR, r["t"], r["J"]) / MA_CM2),
            "J_50h_mA_cm2": float(np.interp(50 * HR, r["t"], r["J"]) / MA_CM2),
            "pass_25h": float(np.interp(25 * HR, r["t"], r["pass_frac"])),
            "t_pass_50_h": r["t_pass_50"] / HR if r["t_pass_50"] else None,
        })
    ref_j25_dt = dt_conv[-1]["J_25h_mA_cm2"]
    for row in dt_conv:
        row["rel_err_J25_vs_finest"] = abs(row["J_25h_mA_cm2"] - ref_j25_dt) / ref_j25_dt
    out["transient_dt_convergence"] = dt_conv

    # 1f. Conservation check (fixed L, no dissolution outflow)
    p_cons = pt.with_updates(v_diss0=0.0, k_si_corr=0.0)
    rc = run_transient_1d(60 * HR, 20.0, p_cons, N_ox=121, dt_max=1.5 * HR, screening_mode="miec")
    oh_tot_in = float(rc["L"][-1] * p_cons.c_max)
    out["mass_conservation"] = {
        "max_abs_err_oh_m2": float(np.max(np.abs(rc["mass_err_oh"]))),
        "rel_err_oh": float(np.max(np.abs(rc["mass_err_oh"])) / max(oh_tot_in, 1.0)),
        "max_abs_err_nd_m2": float(np.max(np.abs(rc["mass_err_nd"]))),
        "rel_err_nd": float(np.max(np.abs(rc["mass_err_nd"])) / (p_cons.L_0 * p_cons.N_d0)),
    }

    # 1g. 2D axisymmetric Holm/Newman convergence (+ one refinement beyond n=72)
    holm_conv = []
    for n in [24, 48, 72, 96]:
        r2 = solve_pinhole_resistance_2d(50 * NM, 0.0, 5000 * NM, 5000 * NM, p.kappa_el,
                                         nr=n, nz=n, stretch_r=4.0, stretch_z=4.0)
        holm_conv.append({
            "nr_nz": n, "R_2d_ohm": r2["R_total"], "R_holm_ohm": r2["R_holm"],
            "rel_err_holm": (r2["R_total"] - r2["R_holm"]) / r2["R_holm"],
            "flux_cons_err": r2["cons_err"],
        })
    out["pinhole_2d_holm_convergence"] = holm_conv

    # Reservoir domain-size independence H_el/a and R_cell/a
    dom2d_conv = []
    for ratio in [25, 50, 100, 200]:
        r2 = solve_pinhole_resistance_2d(50 * NM, 0.0, ratio * 50 * NM, ratio * 50 * NM,
                                         p.kappa_el, nr=60, nz=60, stretch_r=4.0, stretch_z=4.0)
        dom2d_conv.append({
            "R_and_H_over_a": ratio, "R_2d_ohm": r2["R_total"],
            "rel_err_holm": (r2["R_total"] - r2["R_holm"]) / r2["R_holm"],
            "flux_cons_err": r2["cons_err"],
        })
    out["pinhole_2d_domain_convergence"] = dom2d_conv

    # 1h. QSS timescale separation audit (RC time = eps_ox * eps_0 / sigma_e0 [s], independent of L_0)
    tau_e_transit = (p.L_0 ** 2) / (p.sigma_e0 / (Q_E * p.N_d0) * p.v_th)
    tau_e_rc = p.eps_ox * EPS_0 / p.sigma_e0
    tau_ion_fast = (p.L_0 ** 2) / (1e-16 * 40.0)
    tau_ion_typ = (p.L_0 ** 2) / (1e-21 * 40.0)
    out["qss_timescale_audit"] = {
        "tau_e_transit_s": tau_e_transit,
        "tau_e_RC_ox_s": tau_e_rc,
        "tau_ion_at_1e-16_m2s_s": tau_ion_fast,
        "tau_ion_at_1e-21_m2s_s": tau_ion_typ,
        "ratio_max_tau_e_over_fast_tau_ion": max(tau_e_transit, tau_e_rc) / tau_ion_fast,
    }

    save_json("verification_convergence.json", out)
    print(f"  MS max rel err: {max(r['rel_err_E_s'] for r in ms_rows):.3e}")
    print(f"  Stefan max rel err: {stefan_err:.3e}")
    print(f"  N_ox=121 vs 481 J(25h) rel diff: {nox_conv[2]['rel_err_J25_vs_finest']:.3e}")
    print(f"  dt_max=2.5h vs 0.5h J(25h) rel diff: {dt_conv[2]['rel_err_J25_vs_finest']:.3e}")
    print(f"  2D Holm n=96 rel err: {holm_conv[-1]['rel_err_holm']:+.4e}")
    return out


# ==============================================================================
# 2. ELECTRONIC TRANSPORT: J-V, V_oc, BURIED vs ADAPTIVE, HU 2014 / SCHEUERMANN 2016
# ==============================================================================
def run_electronic_study():
    print("\n[2/7] Electronic thickness scaling & adaptive vs buried junctions...")
    p = default_params()
    xi = build_ox_mesh(41)
    Nd = np.full_like(xi, p.N_d0)
    rho0 = np.zeros_like(xi)

    # 2a. J-V curves for adaptive (chi=1) vs partial (0.5) vs buried (0) at low J_0_oer (Mills-Lin-Boettcher)
    V_apps = np.linspace(-0.65, 0.55, 61)
    mlb = {}
    for chi in [0.0, 0.5, 1.0]:
        pc = p.with_updates(chi_adapt=chi, J_0_oer=1e-7)
        J_arr, Vph_arr, PhiB_arr, eta_arr = [], [], [], []
        for va in V_apps:
            op = solve_coupled_operating_point(float(va), 10 * NM, xi, Nd, rho0, pc, use_full_dd=False)
            J_arr.append(op["J"] / MA_CM2)
            Vph_arr.append(op["V_ph"])
            PhiB_arr.append(op["Phi_B_eff"])
            eta_arr.append(op["eta_cat"])
        mlb[f"chi_{chi:.1f}"] = {
            "V_app_V": V_apps, "E_RHE_V": 1.23 + V_apps,
            "J_mA_cm2": J_arr, "V_ph_V": Vph_arr, "Phi_B_eV": PhiB_arr, "eta_cat_V": eta_arr,
        }
    # Also exact finite-thickness chi(L_cat, lambda_ion) curve
    lam_nm = np.logspace(-1, 2, 40)
    chi_curve = [chi_from_catalyst(5 * NM, p.C_v_cat, p.eps_cat, lm * NM) for lm in lam_nm]

    # 2b. J_ph and V_oc vs thickness L across sigma_e0 (Hu 2014 vs Nunez 2019 vs Scheuermann 2016)
    L_nms = np.geomspace(0.5, 200.0, 35)
    sig_cases = {
        "stoichiometric_insul": 1e-8,   # Scheuermann 2016 tunneling limit
        "low_defect_1e-5": 1e-5,
        "nunez_2019_3e-4": 3.0e-4,      # 3e-6 S/cm (Nunez JPCC 2019)
        "hu_2014_leaky_3e-3": 3.0e-3,   # 3e-5 S/cm (thickness-independent up to 143 nm!)
    }
    thick_sweep = {}
    for label, sig in sig_cases.items():
        ps = p.with_updates(sigma_e0=sig, buried_junction=True)
        ps_mos = p.with_updates(sigma_e0=sig, buried_junction=False)
        J_b, J_m, Voc_b, Voc_m = [], [], [], []
        for lnm in L_nms:
            ob = solve_coupled_operating_point(0.0, lnm * NM, xi, Nd, rho0, ps, use_full_dd=False)
            om = solve_coupled_operating_point(0.0, lnm * NM, xi, Nd, rho0, ps_mos, use_full_dd=False)
            J_b.append(ob["J"] / MA_CM2)
            J_m.append(om["J"] / MA_CM2)
            Voc_b.append(solve_voc(lnm * NM, xi, Nd, rho0, ps, use_full_dd=False))
            Voc_m.append(solve_voc(lnm * NM, xi, Nd, rho0, ps_mos, use_full_dd=False))
        thick_sweep[label] = {
            "sigma_e0_Sm": sig, "L_nm": L_nms,
            "J_buried_mA_cm2": J_b, "J_mos_mA_cm2": J_m,
            "V_oc_buried_V": Voc_b, "V_oc_mos_V": Voc_m,
        }

    # Exact threshold conductivity for <10% loss at J_L = 35 mA/cm2, V_app = 0.0 V (1.23 V vs RHE)
    # Using V_headroom = V_oc(buried) - eta_cat(J_L) ~ 0.58 - 0.27 = 0.31 V (or 0.1 V conservative FF loss)
    sigma_crit_143nm_100mV = p.J_L * (143 * NM) / 0.10
    data = {
        "mlb_adaptive_vs_buried": mlb,
        "chi_vs_lambda_ion": {"lambda_ion_nm": lam_nm, "chi": chi_curve},
        "thickness_vs_sigma": thick_sweep,
        "sigma_crit_143nm_100mV_Sm": sigma_crit_143nm_100mV,
        "sigma_crit_143nm_100mV_Scm": sigma_crit_143nm_100mV / S_CM,
    }
    save_json("electronic_study.json", data)

    # Plot Fig 1
    fig, axes = plt.subplots(1, 3, figsize=(13.5, 4.0))
    ax = axes[0]
    for chi, ls, lbl in [(0.0, "-", r"Buried ($\chi=0$)"),
                         (0.5, "--", r"Partial ($\chi=0.5$)"),
                         (1.0, ":", r"Adaptive ($\chi=1$)")]:
        d = mlb[f"chi_{chi:.1f}"]
        ax.plot(d["E_RHE_V"], d["J_mA_cm2"], ls=ls, lw=2.2, label=lbl)
    ax.set_xlim(0.7, 1.55); ax.set_ylim(-2, 38)
    ax.set_xlabel("Potential (V vs RHE)"); ax.set_ylabel(r"$J_{\rm ph}$ (mA cm$^{-2}$)")
    ax.set_title("(a) Buried vs adaptive catalyst\n(MLB 2014 limit, $L=10$ nm)")
    ax.grid(alpha=0.3); ax.legend(fontsize=8)

    ax = axes[1]
    styles = [("stoichiometric_insul", "#b22222", "-", r"Insul. ($10^{-8}$ S/m): WKB"),
              ("low_defect_1e-5", "#e67e22", "--", r"$10^{-5}$ S/m"),
              ("nunez_2019_3e-4", "#1f77b4", "-.", r"Nunez 2019 ($3\times10^{-4}$ S/m)"),
              ("hu_2014_leaky_3e-3", "#2ca02c", ":", r"Leaky ($3\times10^{-3}$ S/m)")]
    for k, col, ls, lbl in styles:
        d = thick_sweep[k]
        ax.semilogx(d["L_nm"], d["J_buried_mA_cm2"], color=col, ls=ls, lw=2.2, label=lbl)
    ax.axvline(143, color="gray", ls="--", lw=1, alpha=0.6)
    ax.text(135, 4, "143 nm\n(Hu 2014)", fontsize=7, ha="right", color="gray")
    ax.set_xlabel(r"Oxide thickness $L$ (nm)"); ax.set_ylabel(r"$J_{\rm ph}$ at 1.23 V vs RHE (mA cm$^{-2}$)")
    ax.set_title("(b) Tunneling vs defect-band hopping\n(buried $n$-$p^+$-Si)")
    ax.set_ylim(-1, 38); ax.grid(alpha=0.3); ax.legend(fontsize=7.5)

    ax = axes[2]
    for k, col, ls, lbl in styles[1:]:
        d = thick_sweep[k]
        ax.semilogx(d["L_nm"], d["V_oc_mos_V"], color=col, ls=ls, lw=2.0, label=f"MOS {lbl}")
    ax.semilogx(thick_sweep["nunez_2019_3e-4"]["L_nm"],
                thick_sweep["nunez_2019_3e-4"]["V_oc_buried_V"],
                color="black", ls="-", lw=1.6, label="Buried homojunction")
    ax.set_xlabel(r"Oxide thickness $L$ (nm)"); ax.set_ylabel(r"$V_{\rm oc}$ (V)")
    ax.set_title(r"(c) Dielectric voltage division ($\Pi_{\rm cap}$)" + "\non MOS vs buried $V_{\\rm oc}$")
    ax.grid(alpha=0.3); ax.legend(fontsize=7.5)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig1_electronic_limits.png"), dpi=160)
    plt.close(fig)
    return data


# ==============================================================================
# 3. TRANSIENT SELF-PASSIVATION, DISSOLUTION RECOVERY, MIEC vs MPNP, REDOX CYCLING
# ==============================================================================
def run_transient_mechanisms():
    print("\n[3/7] Transient 1D self-passivation, MIEC vs mPNP, Cl & reactivation...")
    p_base = default_params(L_0=100 * NM, V_app=0.30, D_ion=1e-21, k_pass=1e-26,
                            v_diss0=0.05 * NM / HR, sigma_p_ratio=1e-2, buried_junction=True)

    # 3a. Compare full 1D ALE PDE (MIEC) with exact 2-stage analytic passivation ODE (no dissolution!)
    p_nodiss = p_base.with_updates(v_diss0=0.0, k_si_corr=0.0, D_ion=1e-21)
    r_pde = run_transient_1d(200 * HR, 5.0, p_nodiss, N_ox=121, dt_max=1.5 * HR,
                             growth_factor=1.03, screening_mode="miec")
    # Analytic ODE parameters (zero free fit! straight from physics!)
    # Note: c_s = _interface_bc_c_minus(dpsi_H), dV_avail = V_oc(buried) + V_app - eta_cat(mean)
    dpsi_H_0 = r_pde["dpsi_H"][0]
    c_s = _interface_bc_c_minus(dpsi_H_0, p_nodiss)
    V_oc_b = p_nodiss.n_id_buried * p_nodiss.v_th * math.log(p_nodiss.J_L / p_nodiss.J_0_buried + 1.0)
    dV_avail = V_oc_b + p_nodiss.V_app - oer_overpotential(0.1 * p_nodiss.J_L, p_nodiss)
    sig_p = p_nodiss.sigma_e0 * p_nodiss.sigma_p_ratio
    # Exact Bikerman-Stefan-Wagner analytic ODE (ZERO free parameters!)
    ana = analytic_passivation_ode(
        r_pde["t"], p_nodiss.L_0, p_nodiss.J_L, dV_avail,
        p_nodiss.D_ion, c_s, c_s + p_nodiss.N_d0, p_nodiss.sigma_e0, sig_p, p_nodiss.v_th,
        exact_bikerman=True, N_d0=p_nodiss.N_d0, c_max=p_nodiss.c_max
    )
    ana_naive = analytic_passivation_ode(
        r_pde["t"], p_nodiss.L_0, p_nodiss.J_L, dV_avail,
        p_nodiss.D_ion, c_s, c_s + p_nodiss.N_d0, p_nodiss.sigma_e0, sig_p, p_nodiss.v_th,
        exact_bikerman=False
    )
    # Direct 6-point PDE verification of lambda(nu) = (1+2*nu) - 2*sqrt(nu+nu^2)
    lambda_verif = []
    for nu in [0.05, 0.1, 0.25, 0.5, 1.0, 2.0]:
        pnu = p_nodiss.with_updates(N_d0=nu * p_nodiss.c_max, k_pass=5e-26, V_app=0.50,
                                    sigma_p_ratio=1e-2, D_ion=1e-21, L_0=100 * NM)
        t_eval = 20.0 * HR if nu <= 0.25 else 80.0 * HR * min(nu, 2.0)
        rnu = run_transient_1d(t_eval, 5.0, pnu, N_ox=121, dt_max=t_eval / 80.0,
                               growth_factor=1.04, screening_mode="miec")
        # Extract measured lambda = l_p(t)^2 / (2 * t * D_ion * dpsi_ox / V_T)
        idx_e = int(np.argmin(np.abs(rnu["pass_frac"] - 0.5)))
        t_m = rnu["t"][idx_e]
        lp_m = rnu["l_p_eff"][idx_e]
        dpsi_m = rnu["dpsi_ox"][idx_e]
        K_meas = (lp_m ** 2) / (2.0 * max(t_m, 1.0))
        K_dr = pnu.D_ion * (dpsi_m / pnu.v_th)
        lam_num = K_meas / K_dr
        lam_th = bikerman_stefan_lambda(nu)
        lambda_verif.append({
            "nu_Nd_over_cmax": nu, "t_at_half_h": t_m / HR,
            "dpsi_ox_V": dpsi_m, "lambda_pde": lam_num, "lambda_exact": lam_th,
            "rel_err": abs(lam_num - lam_th) / lam_th,
        })
    # Fit effective log-log slope of J(t) in Stage 2 (2h..40h)
    m2 = (r_pde["t"] >= 2 * HR) & (r_pde["t"] <= 40 * HR)
    slope_stage2 = float(np.polyfit(np.log(r_pde["t"][m2]), np.log(r_pde["J"][m2]), 1)[0])

    # 3b. Coupled passivation + dissolution (non-monotonic J(t) recovery signature!)
    r_miec_diss = run_transient_1d(1200 * HR, 10.0, p_base, N_ox=61, dt_max=8 * HR, screening_mode="miec")
    r_mpnp_g0 = run_transient_1d(500 * HR, 20.0, p_base, N_ox=61, dt_max=5 * HR, screening_mode="mpnp", gamma_cat=0.0)
    # Hydrated pore / adaptive surface (chi=1 -> dpsi_H=0 so K+ enters freely!)
    p_hyd = p_base.with_updates(chi_adapt=1.0, buried_junction=True)
    r_mpnp_hyd = run_transient_1d(500 * HR, 20.0, p_hyd, N_ox=61, dt_max=5 * HR, screening_mode="mpnp", gamma_cat=0.37)

    # 3c. Dong 2023 residual Cl effect (water-treated f_Cl=0 vs 1.5 at% vs 3 at% Cl)
    cl_cases = {}
    for f_cl in [0.0, 0.015, 0.03]:
        pc = p_base.with_updates(L_0=100 * NM, f_Cl=f_cl, D_ion=1e-22, v_diss0=0.10 * NM / HR,
                                 sigma_p_ratio=5e-2, V_app=0.30)
        rc = run_transient_1d(1200 * HR, 100.0, pc, N_ox=61, dt_max=10 * HR, screening_mode="miec")
        cl_cases[f"Cl_{100*f_cl:.1f}pct"] = {
            "f_Cl": f_cl, "t_h": rc["t"] / HR, "L_nm": rc["L"] * 1e9,
            "J_mA_cm2": rc["J"] / MA_CM2, "r_diss_nm_h": rc["r_diss"] * HR / NM,
            "t_diss_fail_h": rc["t_diss_fail"] / HR if rc["t_diss_fail"] else None,
            "t_bt_h": rc["t_bt"] / HR if rc["t_bt"] else None,
            "Q_fuel_C_cm2": float(np.trapezoid(rc["J"], rc["t"]) * 1e-4),
        }

    # 3d. Reversible defect reactivation (redox cycling / k_act > 0) & Miller-Abrahams vs linear
    react_cases = {}
    for k_act in [0.0, 1e-5, 1e-4]:
        pr = p_nodiss.with_updates(k_act=k_act)
        rr = run_transient_1d(200 * HR, 5.0, pr, N_ox=61, dt_max=2 * HR, screening_mode="miec")
        react_cases[f"k_act_{k_act:.0e}"] = {
            "k_act_s": k_act, "t_h": rr["t"] / HR,
            "J_mA_cm2": rr["J"] / MA_CM2, "pass_frac": rr["pass_frac"],
        }

    # 3e. Miller-Abrahams hopping vs linear conductivity law
    p_ma = p_nodiss.with_updates(hopping_mode="miller_abrahams", gamma_ma=6.0)
    r_ma = run_transient_1d(200 * HR, 5.0, p_ma, N_ox=61, dt_max=2 * HR, screening_mode="miec")

    # 3f. Voltage acceleration check (V_app = 0.0, 0.30, 0.60, 1.00 V vs E_OER^0)
    v_acc = []
    for va in [0.0, 0.30, 0.60, 1.00]:
        pv = p_nodiss.with_updates(V_app=va)
        rv = run_transient_1d(100 * HR, 2.0, pv, N_ox=61, dt_max=1 * HR, screening_mode="miec")
        v_acc.append({
            "V_app_V": va, "E_RHE_V": 1.23 + va,
            "t_pass_50_h": rv["t_pass_50"] / HR if rv["t_pass_50"] else None,
            "J_50h_mA_cm2": float(np.interp(50 * HR, rv["t"], rv["J"]) / MA_CM2),
            "pass_50h": float(np.interp(50 * HR, rv["t"], rv["pass_frac"])),
        })

    # 3g. Stage 1 linear vs Stage 2 parabolic demonstration (smaller k_pass, larger D_ion or thicker film)
    p_s1 = p_nodiss.with_updates(L_0=100 * NM, sigma_e0=1e-3, sigma_p_ratio=5e-2, D_ion=1e-21, V_app=0.80)
    r_s1 = run_transient_1d(100 * HR, 1.0, p_s1, N_ox=81, dt_max=0.5 * HR, screening_mode="miec")

    # Save compact summary
    data = {
        "stage2_loglog_slope_J_vs_t": slope_stage2,
        "analytic_crossover_t_c_s": ana["t_c"],
        "analytic_crossover_l_pc_nm": ana["l_p_c"] * 1e9,
        "bikerman_lambda_verification": lambda_verif,
        "miec_vs_analytic_25h": {
            "J_pde_25h_mA_cm2": float(np.interp(25 * HR, r_pde["t"], r_pde["J"]) / MA_CM2),
            "J_bikerman_25h_mA_cm2": float(np.interp(25 * HR, r_pde["t"], ana["J"]) / MA_CM2),
            "J_naive_25h_mA_cm2": float(np.interp(25 * HR, r_pde["t"], ana_naive["J"]) / MA_CM2),
            "lp_pde_25h_nm": float(np.interp(25 * HR, r_pde["t"], r_pde["l_p_eff"]) * 1e9),
            "lp_bikerman_25h_nm": float(np.interp(25 * HR, r_pde["t"], ana["l_p"]) * 1e9),
            "lp_naive_25h_nm": float(np.interp(25 * HR, r_pde["t"], ana_naive["l_p"]) * 1e9),
        },
        "nonmonotonic_recovery": {
            "J_min_mA_cm2": float(np.min(r_miec_diss["J"]) / MA_CM2),
            "t_at_J_min_h": float(r_miec_diss["t"][int(np.argmin(r_miec_diss["J"]))] / HR),
            "J_end_mA_cm2": float(r_miec_diss["J"][-1] / MA_CM2),
            "L_end_nm": float(r_miec_diss["L"][-1] * 1e9),
        },
        "miec_vs_mpnp": {
            "miec_pass_500h": float(np.interp(500 * HR, r_miec_diss["t"], r_miec_diss["pass_frac"])),
            "miec_J_500h_mA_cm2": float(np.interp(500 * HR, r_miec_diss["t"], r_miec_diss["J"]) / MA_CM2),
            "mpnp_g0_pass_500h": float(r_mpnp_g0["pass_frac"][-1]),
            "mpnp_g0_J_500h_mA_cm2": float(r_mpnp_g0["J"][-1] / MA_CM2),
            "mpnp_g0_dpsi_ox_500h_V": float(r_mpnp_g0["dpsi_ox"][-1]),
            "mpnp_hyd_pass_500h": float(r_mpnp_hyd["pass_frac"][-1]),
            "mpnp_hyd_J_500h_mA_cm2": float(r_mpnp_hyd["J"][-1] / MA_CM2),
            "mpnp_hyd_dpsi_ox_500h_V": float(r_mpnp_hyd["dpsi_ox"][-1]),
            "mpnp_hyd_c0_500h": float(r_mpnp_hyd["c_m_0"][-1]),
            "miec_t_bt_h": r_miec_diss["t_bt"] / HR if r_miec_diss["t_bt"] else None,
            "mpnp_g0_t_bt_h": r_mpnp_g0["t_bt"] / HR if r_mpnp_g0["t_bt"] else None,
            "mpnp_hyd_t_bt_h": r_mpnp_hyd["t_bt"] / HR if r_mpnp_hyd["t_bt"] else None,
        },
        "cl_sensitivity_dong2023": {
            k: {kk: vv for kk, vv in v.items() if not isinstance(vv, (np.ndarray, list))}
            for k, v in cl_cases.items()
        },
        "miller_abrahams_vs_linear": {
            "linear_J_100h_mA_cm2": float(np.interp(100 * HR, r_pde["t"], r_pde["J"]) / MA_CM2),
            "ma_J_100h_mA_cm2": float(np.interp(100 * HR, r_ma["t"], r_ma["J"]) / MA_CM2),
            "linear_pass_100h": float(np.interp(100 * HR, r_pde["t"], r_pde["pass_frac"])),
            "ma_pass_100h": float(np.interp(100 * HR, r_ma["t"], r_ma["pass_frac"])),
        },
        "reactivation_steady": {
            k: {"k_act_s": v["k_act_s"], "J_end_mA_cm2": float(v["J_mA_cm2"][-1]), "pass_end": float(v["pass_frac"][-1])}
            for k, v in react_cases.items()
        },
        "voltage_acceleration": v_acc,
        "stage1_test": {
            "t_p50_h": r_s1["t_pass_50"] / HR if r_s1["t_pass_50"] else None,
            "J_end_mA_cm2": float(r_s1["J"][-1] / MA_CM2),
        },
    }
    save_json("transient_mechanisms.json", data)

    # Plot Fig 2
    fig, axes = plt.subplots(2, 2, figsize=(11.5, 8.2))
    ax = axes[0, 0]
    m = r_pde["t"] > 0
    ax.loglog(r_pde["t"][m] / HR, r_pde["J"][m] / MA_CM2, lw=2.3, color="#1f77b4", label="1D ALE PDE (MIEC)")
    ax.loglog(r_pde["t"][m] / HR, ana["J"][m] / MA_CM2, "--", lw=2.0, color="#d62728",
              label=r"Exact Bikerman-Stefan $\lambda(\nu)$")
    ax.loglog(r_pde["t"][m] / HR, ana_naive["J"][m] / MA_CM2, "-.", lw=1.4, color="gray",
              label="Naive linear NP")
    ax.loglog(r_ma["t"][r_ma["t"] > 0] / HR, r_ma["J"][r_ma["t"] > 0] / MA_CM2, ":", lw=2.0, color="#2ca02c",
              label="Miller-Abrahams hopping")
    ax.text(4, 2.2, f"Stage 2 slope = {slope_stage2:.3f}\n(exact: -0.500)", fontsize=8.0,
            bbox=dict(boxstyle="round", fc="white", alpha=0.85))
    ax.set_xlabel("Time (h)"); ax.set_ylabel(r"$J_{\rm ph}$ (mA cm$^{-2}$)")
    ax.set_title("(a) Self-passivation decay law (no dissolution)")
    ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=7.3)

    ax = axes[0, 1]
    ax.plot(r_miec_diss["t"] / HR, r_miec_diss["J"] / MA_CM2, lw=2.2, color="#1f77b4",
            label="MIEC + dissolution")
    ax.plot(r_mpnp_g0["t"] / HR, r_mpnp_g0["J"] / MA_CM2, "--", lw=2.0, color="#ff7f0e",
            label=r"mPNP ($\gamma_+=0$, anion-only)")
    ax.plot(r_mpnp_hyd["t"] / HR, r_mpnp_hyd["J"] / MA_CM2, ":", lw=2.2, color="#2ca02c",
            label=r"mPNP hydrated ($\gamma_+=0.37, \chi=1$)")
    ax.set_xlabel("Time (h)"); ax.set_ylabel(r"$J_{\rm ph}$ (mA cm$^{-2}$)")
    ax.set_title("(b) MIEC vs mPNP & dissolution-assisted recovery")
    ax.set_ylim(0, 38); ax.grid(alpha=0.3); ax.legend(fontsize=7.8)

    ax = axes[1, 0]
    for k, col, ls, lbl in [("Cl_0.0pct", "#2ca02c", "-", "0 at% Cl (water-treated)"),
                            ("Cl_1.5pct", "#ff7f0e", "--", "1.5 at% Cl"),
                            ("Cl_3.0pct", "#d62728", ":", "3.0 at% Cl (as-deposited)")]:
        d = cl_cases[k]
        ax.plot(d["t_h"], d["L_nm"], color=col, ls=ls, lw=2.2, label=f"{lbl} ($Q$={d['Q_fuel_C_cm2']:.0f} C/cm²)")
    ax.set_xlabel("Time (h)"); ax.set_ylabel(r"Oxide thickness $L(t)$ (nm)")
    ax.set_title("(c) Residual Cl acceleration (Dong 2023 parameterization)")
    ax.grid(alpha=0.3); ax.legend(fontsize=7.8)

    ax = axes[1, 1]
    for k, col, ls, lbl in [("k_act_0e+00", "#1f77b4", "-", r"Irreversible ($k_{\rm act}=0$)"),
                            ("k_act_1e-05", "#ff7f0e", "--", r"$k_{\rm act}=10^{-5}$ s$^{-1}$"),
                            ("k_act_1e-04", "#2ca02c", ":", r"$k_{\rm act}=10^{-4}$ s$^{-1}$")]:
        d = react_cases[k]
        ax.plot(d["t_h"], d["J_mA_cm2"], color=col, ls=ls, lw=2.2, label=lbl)
    ax.set_xlabel("Time (h)"); ax.set_ylabel(r"$J_{\rm ph}$ (mA cm$^{-2}$)")
    ax.set_title("(d) Reversible reactivation (redox cycling)")
    ax.set_ylim(0, 38); ax.grid(alpha=0.3); ax.legend(fontsize=8)

    # Plot Fig 6: Exact Bikerman-Stefan-Wagner theorem verification
    fig6, axes6 = plt.subplots(1, 2, figsize=(10.5, 4.0))
    nu_plot = np.geomspace(0.02, 5.0, 120)
    lam_plot = [bikerman_stefan_lambda(v) for v in nu_plot]
    ax = axes6[0]
    ax.loglog(nu_plot, lam_plot, "-", lw=2.2, color="#1f77b4",
              label=r"Exact: $(1+2\nu)-2\sqrt{\nu+\nu^2}$")
    ax.loglog(nu_plot, 1.0 / (4.0 * nu_plot), "--", lw=1.4, color="gray",
              label=r"Asymptote $1/(4\nu)$ ($\nu\gg 1$)")
    ax.loglog([r["nu_Nd_over_cmax"] for r in lambda_verif],
              [r["lambda_pde"] for r in lambda_verif], "o", ms=7, color="#d62728",
              label="Full 1D ALE PDE")
    ax.set_xlabel(r"Trap-to-steric ratio $\nu = N_{d,0} / c_{\max}$")
    ax.set_ylabel(r"Passivation speed factor $\lambda(\nu) = K / K_{\rm dr}$")
    ax.set_title("(a) Exact Bikerman-Stefan-Wagner theorem")
    ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=8)

    ax = axes6[1]
    # Sort snapshots by physical time t (NOT lexicographic key!) and pick t ~ 20 h (mid-passivation)
    pr = sorted(r_pde["profiles"].values(), key=lambda d: d["t"])[0]
    s_coord = (1.0 - pr["xi"]) / max(float(np.trapezoid((pr["N_d"] < 0.5 * p_nodiss.N_d0).astype(float), pr["xi"])), 1e-6)
    ax.plot(pr["xi"], pr["c_m"] / p_nodiss.c_max, lw=2.2, color="#1f77b4", label=r"$c_{{\rm OH}^-}/c_{\max}$ (PDE)")
    ax.plot(pr["xi"], pr["N_d"] / p_nodiss.N_d0, "--", lw=2.0, color="#d62728", label=r"$N_d / N_{d,0}$ (PDE)")
    lam0 = bikerman_stefan_lambda(p_nodiss.N_d0 / p_nodiss.c_max)
    u_fan = np.where((s_coord >= 0.0) & (s_coord <= 1.0), 0.5 * (1.0 - lam0 * s_coord), np.nan)
    ax.plot(pr["xi"], u_fan, ":", lw=2.2, color="#2ca02c", label=r"Rarefaction $\frac{1}{2}(1-\lambda s)$")
    ax.set_xlabel(r"Normalized position $\xi = x / L_0$ (electrolyte at $\xi=1$)")
    ax.set_ylabel("Normalized concentration")
    ax.set_title(f"(b) Rarefaction-shock front ($t={pr['t']/HR:.1f}$ h)")
    ax.set_ylim(-0.05, 1.08); ax.grid(alpha=0.3); ax.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig6_bikerman_stefan_theorem.png"), dpi=160)
    plt.close(fig6)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig2_transient_mechanisms.png"), dpi=160)
    plt.close(fig)
    print(f"  Stage 2 log-log slope = {slope_stage2:.4f} (exact -0.500)")
    print(f"  Non-monotonic J min={data['nonmonotonic_recovery']['J_min_mA_cm2']:.2f} mA/cm2 at {data['nonmonotonic_recovery']['t_at_J_min_h']:.1f}h -> end={data['nonmonotonic_recovery']['J_end_mA_cm2']:.2f}")
    return data


# ==============================================================================
# 4. 5-REGIME OPERATING / FAILURE MAP & ANALYTICAL SCALING BOUNDARIES
# ==============================================================================
def run_regime_map():
    print("\n[4/7] Computing 5-regime operating map in (L_0, D_ion) and (L_0, sigma_e0)...")
    # Target service horizon: t_target = 1000 h (~42 days)
    t_target = 1000.0 * HR
    p_base = default_params(V_app=0.30, buried_junction=True, v_diss0=0.05 * NM / HR,
                            sigma_p_ratio=1e-2, k_pass=1e-26)
    L_grid = np.geomspace(1.0, 250.0, 16)       # nm
    D_grid = np.geomspace(1e-23, 1e-17, 15)     # m^2 s^-1

    # Regimes:
    # 0 = Active stable (J >= 0.5*J_L throughout t_target, L > 0.2*L_0, c0 < c_bt_crit, non-pinhole)
    # 1 = Ohmic / tunneling-limited initially (J_0 < 0.5 * J_L)
    # 2 = Self-passivation-limited (J drops < 0.5 * J_L before t_target while L > L_min)
    # 3 = Uniform dissolution-limited (L reaches <= 0.1*L_0 or L_min before t_target)
    # 4 = Pinhole-shunt-limited (with Buabthong rho_pin(L), V_oc drops < 0.7 * V_oc0!)
    xi_c = build_ox_mesh(31)
    Nd_c = np.full_like(xi_c, p_base.N_d0)
    rho0 = np.zeros_like(xi_c)
    V_oc_intact = solve_voc(10 * NM, xi_c, Nd_c, rho0, p_base, use_full_dd=False)

    regime_mat = np.zeros((len(D_grid), len(L_grid)), dtype=int)
    Q_fuel_mat = np.zeros((len(D_grid), len(L_grid)), dtype=float)
    t_fail_mat = np.zeros((len(D_grid), len(L_grid)), dtype=float)

    print(f"  [4/7] running {len(L_grid)}x{len(D_grid)} = {len(L_grid)*len(D_grid)} grid points...")
    for j, L_nm in enumerate(L_grid):
        L_m = L_nm * NM
        # Check Buabthong pinhole density at L_m (with cleanroom/baseline rho_pin0 = 1e8 m^-2 = 1e4 cm^-2)
        rho_p = p_base.rho_pin0 * math.exp(-L_m / p_base.L_pin_char)
        R_pin_est = L_m / (math.pi * p_base.a_pin0 ** 2 * p_base.kappa_el) + 1.0 / (4.0 * p_base.kappa_el * p_base.a_pin0)
        R_ox_0 = oxide_area_resistance(L_m, xi_c, Nd_c, p_base)["R_ox"]
        voc_p = solve_pinhole_voc(p_base.a_pin0, L_m, rho_p, R_ox_0, R_pin_est, p_base, pinhole_mode="ohmic_metal")
        pinhole_fail = voc_p < 0.75 * V_oc_intact

        for i, D_ion in enumerate(D_grid):
            p = p_base.with_updates(L_0=L_m, D_ion=D_ion)
            r = run_transient_1d(t_target, max(10.0, t_target * 1e-4), p,
                                 N_ox=35, dt_max=t_target / 40.0, growth_factor=1.08,
                                 screening_mode="miec")
            J0 = r["J"][0]
            Q_fuel = float(np.trapezoid(r["J"], r["t"]) * 1e-4)  # C cm^-2
            Q_fuel_mat[i, j] = Q_fuel

            t_d = r["t_diss_fail"] if r["t_diss_fail"] is not None else math.inf
            t_p = r["t_pass_50"] if r["t_pass_50"] is not None else math.inf
            t_f = min(t_d, t_p, t_target)
            t_fail_mat[i, j] = t_f / HR

            if J0 < 0.5 * p_base.J_L:
                regime_mat[i, j] = 1
            elif pinhole_fail and t_p > 0.05 * t_target:
                regime_mat[i, j] = 4
            elif t_d <= t_target and t_d <= t_p:
                regime_mat[i, j] = 3
            elif t_p <= t_target:
                regime_mat[i, j] = 2
            else:
                regime_mat[i, j] = 0
        if (j + 1) % 4 == 0:
            print(f"    column {j+1}/{len(L_grid)} done", flush=True)

    # Analytic boundary curves overlaid on Fig 3:
    # 1) Dissolution limit: L_diss = v_diss0 * t_target
    L_diss_nm = (p_base.v_diss0 * t_target) / NM
    # 2) Ohmic limit (J_0 = 0.5 * J_L): R_ox = dV_avail / (0.5 * J_L)
    V_oc_b = p_base.n_id_buried * p_base.v_th * math.log(p_base.J_L / p_base.J_0_buried + 1.0)
    dV_av = V_oc_b + p_base.V_app - oer_overpotential(0.5 * p_base.J_L, p_base)
    L_ohm_nm = (p_base.sigma_e0 * dV_av / (0.5 * p_base.J_L)) / NM
    # 3) Passivation boundary t_pass_50 = t_target from coupled dl_p/dt = K/l_p - v_diss
    from scipy.optimize import brentq as _brentq
    dpsi_H0 = (1.0 - p_base.chi_adapt) * oer_overpotential(p_base.J_L, p_base)
    lam_base = bikerman_stefan_lambda(p_base.N_d0 / p_base.c_max)
    sig_p = p_base.sigma_e0 * p_base.sigma_p_ratio
    inv_diff = 1.0 / sig_p - 1.0 / p_base.sigma_e0
    v_d = p_base.v_diss0
    Pe_av = dV_av / p_base.v_th
    D_pass_bound = []
    for lnm in L_grid:
        L_m = lnm * NM
        lp_50 = max(0.0, (dV_av / (0.5 * p_base.J_L) - L_m / p_base.sigma_e0) / inv_diff)
        lp_50 = min(lp_50, L_m)
        if lp_50 <= 0.0:
            D_pass_bound.append(math.nan)
        elif v_d <= 0.0:
            D_pass_bound.append(lp_50 ** 2 / (2.0 * lam_base * (1.0 + Pe_av) * t_target))
        else:
            tau_rhs = v_d * t_target / lp_50
            if -1.0 - math.log(1e-12) / (1.0 - 1e-12) - tau_rhs <= 0.0:
                K_c = v_d * lp_50
            else:
                x_c = _brentq(lambda x: -1.0 - math.log(1.0 - x) / x - tau_rhs, 1e-12, 1.0 - 1e-12, xtol=1e-12)
                K_c = v_d * lp_50 / x_c
            D_pass_bound.append(K_c / (lam_base * (1.0 + Pe_av)))
    D_pass_bound = np.array(D_pass_bound)

    # Also compute exact (L_0, sigma_e0) Q_fuel optimum for fixed D_ion = 1e-21 & v_diss0 = 0.05 nm/h
    L_opt_grid = np.geomspace(2.0, 200.0, 20)
    sig_opt_grid = np.geomspace(1e-5, 1e-2, 13)
    # Defect-coupled Pareto frontier: sigma_e0 propto N_d, D_ion propto (N_d/N_d0)^alpha_coup
    pareto = {}
    for alpha_coup in [0.0, 1.0, 2.0]:
        nd_fac = np.geomspace(0.05, 20.0, 16)
        J0_l, t50_l, Q_l, Lbest_l = [], [], [], []
        for nf in nd_fac:
            sig = p_base.sigma_e0 * nf
            d_i = 1e-22 * (nf ** alpha_coup)
            best_Q = -1.0
            best_row = None
            for lnm in [10, 25, 50, 100, 150]:
                pt_i = p_base.with_updates(L_0=lnm * NM, N_d0=p_base.N_d0 * nf,
                                           sigma_e0=sig, D_ion=d_i, v_diss0=0.05 * NM / HR)
                r = run_transient_1d(2000 * HR, 50.0, pt_i, N_ox=35, dt_max=50 * HR, growth_factor=1.08)
                Qf = float(np.trapezoid(r["J"], r["t"]) * 1e-4)
                if Qf > best_Q:
                    best_Q = Qf
                    best_row = (r["J"][0] / MA_CM2, (r["t_pass_50"] or r["t_diss_fail"] or 2000 * HR) / HR, Qf, lnm)
            J0_l.append(best_row[0]); t50_l.append(best_row[1]); Q_l.append(best_row[2]); Lbest_l.append(best_row[3])
        pareto[f"alpha_{alpha_coup:.1f}"] = {
            "nd_factor": nd_fac, "J0_mA_cm2": J0_l, "t_life_h": t50_l,
            "Q_fuel_C_cm2": Q_l, "L_opt_nm": Lbest_l,
        }

    # Count regimes
    counts = {int(k): int(np.sum(regime_mat == k)) for k in range(5)}
    save_json("regime_map.json", {
        "t_target_h": t_target / HR,
        "L_grid_nm": L_grid, "D_grid_m2s": D_grid,
        "regime_matrix": regime_mat, "Q_fuel_C_cm2": Q_fuel_mat,
        "t_fail_h": t_fail_mat, "regime_counts": counts,
        "L_diss_bound_nm": L_diss_nm, "L_ohm_bound_nm": L_ohm_nm,
        "D_pass_bound_m2s": D_pass_bound,
        "defect_coupled_pareto": pareto,
        "V_oc_intact_V": V_oc_intact,
    })

    # Plot Fig 3
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.3))
    cmap = ListedColormap(["#2ca02c", "#9467bd", "#ff7f0e", "#d62728", "#1f77b4"])
    norm = BoundaryNorm([-0.5, 0.5, 1.5, 2.5, 3.5, 4.5], cmap.N)
    ax = axes[0]
    ax.pcolormesh(L_grid, D_grid, regime_mat, cmap=cmap, norm=norm, shading="nearest")
    ax.axvline(L_diss_nm, color="white", ls="--", lw=2.0, label=r"$L_{\rm diss}=v_{\rm diss} t_*$")
    ax.axvline(L_ohm_nm, color="yellow", ls="--", lw=2.0, label=r"$L_{\rm ohm}$")
    valid_dp = np.isfinite(D_pass_bound)
    ax.plot(L_grid[valid_dp], D_pass_bound[valid_dp], "k-", lw=2.2, label=r"Analytic $t_{\rm pass}=t_*$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(L_grid[0], L_grid[-1]); ax.set_ylim(D_grid[0], D_grid[-1])
    ax.set_xlabel(r"Initial thickness $L_0$ (nm)")
    ax.set_ylabel(r"Ionic diffusivity $D_{\rm ion}$ (m$^2$ s$^{-1}$)")
    ax.set_title(r"(a) 5-regime map at $t_*=1000$ h")
    legend_els = [
        Patch(facecolor="#2ca02c", label="Stable window"),
        Patch(facecolor="#9467bd", label="Ohmic/tun. limited"),
        Patch(facecolor="#ff7f0e", label="Self-passivation"),
        Patch(facecolor="#d62728", label="Dissolution"),
        Patch(facecolor="#1f77b4", label="Pinhole shunt"),
    ]
    ax.legend(handles=legend_els, fontsize=7, loc="lower left", framealpha=0.9)

    ax = axes[1]
    pc_m = ax.pcolormesh(L_grid, D_grid, np.log10(np.maximum(Q_fuel_mat, 1e-1)),
                         shading="nearest", cmap="viridis")
    cbar = plt.colorbar(pc_m, ax=ax)
    cbar.set_label(r"$\log_{10} Q_{\rm fuel}$ (C cm$^{-2}$)")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel(r"Initial thickness $L_0$ (nm)")
    ax.set_ylabel(r"Ionic diffusivity $D_{\rm ion}$ (m$^2$ s$^{-1}$)")
    ax.set_title(r"(b) Delivered charge $Q_{\rm fuel}=\int_0^{t_*} J\,dt$")

    ax = axes[2]
    for k, col, ls, lbl in [("alpha_0.0", "#2ca02c", "-", r"Decoupled ($\alpha=0$)"),
                            ("alpha_1.0", "#ff7f0e", "--", r"Linear ($\alpha=1$)"),
                            ("alpha_2.0", "#d62728", ":", r"Quadratic ($\alpha=2$)")]:
        d = pareto[k]
        ax.semilogx(d["nd_factor"], d["Q_fuel_C_cm2"], color=col, ls=ls, lw=2.2, marker="o", ms=3.5, label=lbl)
    ax.set_xlabel(r"Defect density factor $N_d / N_{d,0}$")
    ax.set_ylabel(r"Max $Q_{\rm fuel}$ over $L_0$ (C cm$^{-2}$, 2000 h)")
    ax.set_title(r"(c) Defect coupling: $D_{\rm ion}\propto N_d^\alpha,\ \sigma_e\propto N_d$")
    ax.grid(alpha=0.3); ax.legend(fontsize=8)

    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig3_regime_map_pareto.png"), dpi=160)
    plt.close(fig)
    print(f"  regime counts: {counts}, L_diss={L_diss_nm:.1f}nm, L_ohm={L_ohm_nm:.1f}nm")
    return counts


# ==============================================================================
# 5. 2D AXISYMMETRIC PINHOLE SHUNTING, CROWDING, LOCAL pH & BUABTHONG 2020
# ==============================================================================
def run_pinhole_study():
    print("\n[5/7] 2D axisymmetric pinhole crowding, shunt collapse & local pH...")
    p = default_params(buried_junction=True)

    # 5a. Aspect-ratio crowding factor R_2d / (R_pore + R_holm) for L/a in [0, 10]
    a_fixed = 50 * NM
    aspect_ratios = [0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0]
    crowding = []
    for ar in aspect_ratios:
        L_m = ar * a_fixed
        r2 = solve_pinhole_resistance_2d(a_fixed, L_m, 5000 * NM, 5000 * NM, p.kappa_el,
                                         nr=72, nz=72, stretch_r=3.5, stretch_z=3.5)
        crowding.append({
            "L_over_a": ar, "R_2d_ohm": r2["R_total"],
            "R_series_est_ohm": r2["R_series_est"],
            "crowding_factor": r2["R_total"] / r2["R_series_est"],
            "cons_err": r2["cons_err"],
        })

    # 5b. V_oc collapse map in (a, rho_pin) for L = 100 nm (ohmic_metal vs low_barrier_diode)
    a_nm_arr = np.geomspace(5.0, 500.0, 14)
    rho_cm2_arr = np.geomspace(1e1, 1e8, 15)   # cm^-2
    voc_ohmic = np.zeros((len(rho_cm2_arr), len(a_nm_arr)))
    voc_diode = np.zeros((len(rho_cm2_arr), len(a_nm_arr)))
    R_ox_100 = (100 * NM) / p.sigma_e0
    for j, anm in enumerate(a_nm_arr):
        a_m = anm * NM
        R_pin = (100 * NM) / (math.pi * a_m * a_m * p.kappa_el) + 1.0 / (4.0 * p.kappa_el * a_m)
        for i, rcm in enumerate(rho_cm2_arr):
            rho_m2 = rcm * 1e4
            voc_ohmic[i, j] = solve_pinhole_voc(a_m, 100 * NM, rho_m2, R_ox_100, R_pin, p, "ohmic_metal")
            voc_diode[i, j] = solve_pinhole_voc(a_m, 100 * NM, rho_m2, R_ox_100, R_pin, p, "low_barrier_diode")

    # 5c. Exact analytic critical pinhole density for 50% V_oc loss (ohmic_metal)
    V_oc0 = p.n_id_buried * p.v_th * math.log(p.J_L / p.J_0_buried + 1.0)
    rho_crit_cm2 = []
    for anm in a_nm_arr:
        a_m = anm * NM
        R_pin = (100 * NM) / (math.pi * a_m * a_m * p.kappa_el) + 1.0 / (4.0 * p.kappa_el * a_m)
        # Shunt draws ~J_L at 0.5*V_oc0
        rho_c = (p.J_L * R_pin / (0.5 * V_oc0)) * 1e-4
        rho_crit_cm2.append(rho_c)

    # 5d. Non-monotonic lifetime / V_oc vs L under Buabthong 2020 pinhole decay rho_pin(L) = rho0*exp(-L/25nm)
    L_bt = np.linspace(5, 160, 32)
    voc_buab, J_buab, rho_buab = [], [], []
    for lnm in L_bt:
        L_m = lnm * NM
        rho_m2 = 1e9 * math.exp(-L_m / (25 * NM))  # 1e5 cm^-2 at L=0 -> ~1e3 at 112 nm
        R_pin = L_m / (math.pi * (50 * NM) ** 2 * p.kappa_el) + 1.0 / (4.0 * p.kappa_el * 50 * NM)
        R_ox = L_m / p.sigma_e0
        vp = solve_pinhole_voc(50 * NM, L_m, rho_m2, R_ox, R_pin, p, "ohmic_metal")
        jp = solve_pinhole_shunted_jv(0.0, 50 * NM, L_m, rho_m2, R_ox, R_pin, p, "ohmic_metal")["J"] / MA_CM2
        voc_buab.append(vp); J_buab.append(jp); rho_buab.append(rho_m2 * 1e-4)

    # 5e. Local OH^- depletion & diffusion-limited corrosion at pinhole bottom (L=100 nm)
    ph_rows = []
    for anm in [10, 50, 100, 500]:
        info = pinhole_local_oh_concentration(anm * NM, 100 * NM, 5000 * NM, 5000 * NM, 1000.0, p)
        ph_rows.append({"a_nm": anm, **info})

    # 5f. Sample 2D potential field for visualization
    field_demo = solve_pinhole_resistance_2d(50 * NM, 100 * NM, 500 * NM, 500 * NM,
                                             p.kappa_el, nr=60, nz=60, stretch_r=3.0, stretch_z=3.0,
                                             return_field=True)

    save_json("pinhole_2d.json", {
        "crowding_vs_aspect": crowding,
        "a_nm_arr": a_nm_arr, "rho_cm2_arr": rho_cm2_arr,
        "voc_ohmic_V": voc_ohmic, "voc_diode_V": voc_diode,
        "rho_crit_50pct_cm2": rho_crit_cm2,
        "buabthong_thickness_tradeoff": {
            "L_nm": L_bt, "rho_pin_cm2": rho_buab, "V_oc_V": voc_buab, "J_0V_mA_cm2": J_buab,
            "L_opt_J_nm": float(L_bt[int(np.argmax(J_buab))]),
            "J_max_mA_cm2": float(np.max(J_buab)),
        },
        "local_oh_depletion_at_100mA_cm2": ph_rows,
    })

    # Plot Fig 4
    fig, axes = plt.subplots(1, 3, figsize=(14.0, 4.1))
    ax = axes[0]
    rc_nm = field_demo["rc"] * 1e9
    zc_nm = field_demo["zc"] * 1e9
    cf = ax.contourf(rc_nm, zc_nm, field_demo["phi"].T, levels=16, cmap="inferno")
    plt.colorbar(cf, ax=ax, label=r"Normalized potential $\phi/\phi_0$")
    ax.add_patch(plt.Rectangle((50, 0), 450, 100, fc="lightsteelblue", ec="black", lw=1.2, alpha=0.85))
    ax.text(275, 50, "Insulating\ncoating", ha="center", va="center", fontsize=8, color="black")
    ax.set_xlim(0, 300); ax.set_ylim(0, 300)
    ax.set_xlabel("r (nm)"); ax.set_ylabel("z (nm)")
    ax.set_title(r"(a) 2D axisymmetric pinhole potential" + "\n($a=50$ nm, $L=100$ nm)")

    ax = axes[1]
    cf2 = ax.pcolormesh(a_nm_arr, rho_cm2_arr, voc_ohmic, shading="nearest", cmap="RdYlGn", vmin=0, vmax=V_oc0)
    plt.colorbar(cf2, ax=ax, label=r"$V_{\rm oc}$ (V)")
    ax.plot(a_nm_arr, rho_crit_cm2, "k--", lw=2.0, label=r"Analytic 50% $V_{\rm oc}$ line")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_ylim(rho_cm2_arr[0], rho_cm2_arr[-1])
    ax.set_xlabel(r"Pinhole radius $a$ (nm)"); ax.set_ylabel(r"Pinhole density $\rho_{\rm pin}$ (cm$^{-2}$)")
    ax.set_title("(b) Pinhole shunt collapse\n(ohmic metal-shorted limit)")
    ax.legend(fontsize=7.5, loc="lower left")

    ax = axes[2]
    ax.plot(L_bt, J_buab, lw=2.2, color="#1f77b4", label=r"$J_{\rm ph}$ at 1.23 V vs RHE")
    ax2 = ax.twinx()
    ax2.plot(L_bt, voc_buab, "--", lw=2.0, color="#d62728", label=r"$V_{\rm oc}$ (V)")
    ax.set_xlabel(r"Coating thickness $L$ (nm)")
    ax.set_ylabel(r"$J_{\rm ph}$ (mA cm$^{-2}$)", color="#1f77b4")
    ax2.set_ylabel(r"$V_{\rm oc}$ (V)", color="#d62728")
    ax.set_title(r"(c) Non-monotonic optimum from" + "\nBuabthong pinhole decay + ohmic loss")
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig4_pinhole_2d.png"), dpi=160)
    plt.close(fig)
    print(f"  crowding factor range: {crowding[0]['crowding_factor']:.4f} .. {max(c['crowding_factor'] for c in crowding):.4f}")
    print(f"  Buabthong L_opt(J) = {L_bt[int(np.argmax(J_buab))]:.1f} nm, J_max = {np.max(J_buab):.2f} mA/cm2")


# ==============================================================================
# 6. MULTILAYER (O/M)_n vs SINGLE-LAYER ANALYSIS (ZHOU ET AL. NAT COMMUN 2026)
# ==============================================================================
def run_multilayer_study():
    print("\n[6/7] Multilayer (O/M)_n vs single-layer trade-off (Zhou 2026)...")
    # Case A: stoichiometric tunneling-dominated oxide (sigma_e0 = 1e-8 S/m)
    p_tun = default_params(sigma_e0=1e-8, v_diss0=0.05 * NM / HR)
    # Case B: leaky defect-hopping oxide (Nunez 2019: sigma_e0 = 3e-4 S/m)
    p_hop = default_params(sigma_e0=3e-4, v_diss0=0.05 * NM / HR)
    rows = []
    for L_nm in [4, 8, 12, 20, 40, 100]:
        for n in [1, 2, 4, 8]:
            rt = multilayer_vs_single_analysis(L_nm * NM, n, p_tun)
            rh = multilayer_vs_single_analysis(L_nm * NM, n, p_hop)
            rows.append({
                "L_tot_nm": L_nm, "n": n, "L_sub_nm": L_nm / n,
                "tun_R_single": rt["R_single"], "tun_R_multi": rt["R_multi"],
                "tun_gain": rt["R_ratio_single_over_multi"],
                "tun_Rc_be_ohm_cm2": rt["R_c_break_even_ohm_m2"] * 1e4,
                "hop_R_single": rh["R_single"], "hop_R_multi": rh["R_multi"],
                "hop_gain": rh["R_ratio_single_over_multi"],
                "pinhole_suppression": rt["pinhole_suppression_factor"],
            })
    save_json("multilayer_zhou2026.json", {"rows": rows})

    # Plot Fig 5
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.0))
    ax = axes[0]
    for n, col, mk in [(2, "#1f77b4", "o"), (4, "#ff7f0e", "s"), (8, "#2ca02c", "^")]:
        sub = [r for r in rows if r["n"] == n]
        ax.semilogy([r["L_tot_nm"] for r in sub], [r["tun_gain"] for r in sub],
                    color=col, marker=mk, lw=2.0, label=f"$n={n}$ (tun., $\\sigma=10^{{-8}}$)")
    ax.axhline(1.0, color="gray", ls="--", lw=1)
    ax.set_xlabel(r"Total oxide thickness $L_{\rm tot}$ (nm)")
    ax.set_ylabel(r"Resistance reduction $R_{\rm single}/R_{\rm multi}$")
    ax.set_title("(a) Tunneling resistance gain of $(O/M)_n$\n(saturates once hopping dominates)")
    ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=8)

    ax = axes[1]
    for n, col, mk in [(2, "#1f77b4", "o"), (4, "#ff7f0e", "s"), (8, "#2ca02c", "^")]:
        sub = [r for r in rows if r["n"] == n]
        ax.semilogy([r["L_tot_nm"] for r in sub], [r["pinhole_suppression"] for r in sub],
                    color=col, marker=mk, lw=2.0, label=f"$n={n}$ ($f_0^{{n-1}}$)")
    ax.set_xlabel(r"Total oxide thickness $L_{\rm tot}$ (nm)")
    ax.set_ylabel(r"Aligned pinhole factor $f_n / f_{\rm single}$")
    ax.set_title("(b) Pinhole misalignment gain\n" + r"($f_0 = \rho_0 \pi a_0^2 = 7.9\times 10^{-7}$)")
    ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=8)
    plt.tight_layout()
    plt.savefig(os.path.join(FIG_DIR, "fig5_multilayer_zhou2026.png"), dpi=160)
    plt.close(fig)


# ==============================================================================
# 7. LITERATURE BENCHMARK SYNTHESIS (ROS 2019 EFFECTIVE D_ion RANGE & PALMOLAHTI 2024)
# ==============================================================================
def run_literature_benchmarks():
    print("\n[7/7] Independent literature benchmarks (Ros 2019, Palmolahti 2024, Hu 2014)...")
    # Ros et al. ACS AMI 2019 (10.1021/acsami.9b05724): ~100 nm ALD TiO2 (anatase), NiFe catalyst,
    # 1 M KOH, continuous decay over ~480 h!
    # Map the EFFECTIVE D_ion range that yields t_pass_50 in [50 h, 480 h] across c_max/N_d0 in [1, 100]!
    p_m = default_params(L_0=100 * NM, V_app=0.30, buried_junction=True, v_diss0=0.0,
                         sigma_e0=3e-4, sigma_p_ratio=1e-2, k_pass=1e-26)
    ros_map = []
    for cmax_mult in [1.0, 10.0, 100.0]:
        pm = p_m.with_updates(c_max=cmax_mult * p_m.N_d0, c_eq_ox=0.1 * cmax_mult * p_m.N_d0)
        lam_m = bikerman_stefan_lambda(pm.N_d0 / pm.c_max)
        V_oc_b = pm.n_id_buried * pm.v_th * math.log(pm.J_L / pm.J_0_buried + 1.0)
        dV_av = V_oc_b + pm.V_app - oer_overpotential(0.5 * pm.J_L, pm)
        sig_p = pm.sigma_e0 * pm.sigma_p_ratio
        lp_50 = (dV_av / (0.5 * pm.J_L) - pm.L_0 / pm.sigma_e0) / (1.0 / sig_p - 1.0 / pm.sigma_e0)
        lp_50 = min(max(lp_50, 1e-9), pm.L_0)
        Pe_av = dV_av / pm.v_th
        for t_h in [50.0, 150.0, 480.0]:
            D_est = lp_50 ** 2 / (2.0 * lam_m * (1.0 + Pe_av) * (t_h * HR))
            ros_map.append({
                "c_max_over_N_d0": cmax_mult, "t_pass_50_target_h": t_h,
                "lambda_nu": lam_m,
                "D_ion_eff_m2s": D_est, "D_ion_eff_cm2s": D_est / CM2_S,
            })

    # Palmolahti 2024 microstructure archetypes in 1 M NaOH (qualitative-to-quantitative parameter mapping!)
    archetypes = {
        "Ti3+_rich_rutile": dict(sigma_e0=3e-3, D_ion=1e-24, v_diss0=0.005 * NM / HR, rho_pin0=1e6),
        "amorphous_aTiO2":  dict(sigma_e0=3e-4, D_ion=1e-21, v_diss0=0.05 * NM / HR, rho_pin0=1e8),
        "anatase_GB_leaky": dict(sigma_e0=3e-3, D_ion=1e-17, v_diss0=0.10 * NM / HR, rho_pin0=1e8),
    }
    arch_res = {}
    for name, kw in archetypes.items():
        pa = default_params(L_0=100 * NM, V_app=0.30, buried_junction=True, **kw)
        ra = run_transient_1d(500 * HR, 10.0, pa, N_ox=51, dt_max=5 * HR, screening_mode="miec")
        arch_res[name] = {
            "t_bt_h": ra["t_bt"] / HR if ra["t_bt"] is not None else None,
            "t_pass_50_h": ra["t_pass_50"] / HR if ra["t_pass_50"] is not None else None,
            "J_0_mA_cm2": float(ra["J"][0] / MA_CM2),
            "J_end_mA_cm2": float(ra["J"][-1] / MA_CM2),
            "L_end_nm": float(ra["L"][-1] * 1e9),
            "pass_end": float(ra["pass_frac"][-1]),
            "Q_fuel_C_cm2": float(np.trapezoid(ra["J"], ra["t"]) * 1e-4),
        }

    # Sensitivity table: vary eps_ox, Phi_B0, sigma_p_ratio, chi_adapt independently
    sens = []
    p0 = default_params(L_0=50 * NM, V_app=0.30, D_ion=1e-21, v_diss0=0.05 * NM / HR, buried_junction=False)
    r_ref = run_transient_1d(200 * HR, 10.0, p0, N_ox=41, dt_max=5 * HR, screening_mode="miec")
    base_Q = float(np.trapezoid(r_ref["J"], r_ref["t"]) * 1e-4)
    sens.append({"param": "baseline_MOS", "value": "default", "J0_mA_cm2": float(r_ref["J"][0]/MA_CM2),
                 "J_end_mA_cm2": float(r_ref["J"][-1]/MA_CM2), "Q_fuel_C_cm2": base_Q,
                 "t_bt_h": r_ref["t_bt"]/HR if r_ref["t_bt"] else None})
    for name, val in [("eps_ox", 15.0), ("eps_ox", 60.0), ("Phi_B0", 0.75), ("Phi_B0", 0.95),
                      ("sigma_p_ratio", 1e-3), ("sigma_p_ratio", 1e-1),
                      ("chi_adapt", 1.0), ("alpha_diss", 0.5)]:
        ps = p0.with_updates(**{name: val})
        rs = run_transient_1d(200 * HR, 10.0, ps, N_ox=41, dt_max=5 * HR, screening_mode="miec")
        sens.append({"param": name, "value": val, "J0_mA_cm2": float(rs["J"][0]/MA_CM2),
                     "J_end_mA_cm2": float(rs["J"][-1]/MA_CM2),
                     "Q_fuel_C_cm2": float(np.trapezoid(rs["J"], rs["t"]) * 1e-4),
                     "t_bt_h": rs["t_bt"]/HR if rs["t_bt"] else None})

    save_json("literature_benchmarks.json", {
        "ros_2019_effective_D_ion_range": ros_map,
        "palmolahti_2024_microstructure_archetypes": arch_res,
        "sensitivity_table": sens,
    })
    print("  archetypes:", {k: (v["t_bt_h"], v["t_pass_50_h"]) for k, v in arch_res.items()})


def main():
    t0 = time.time()
    print("=== PC-012739 Coupled Ion & Carrier Transport Suite ===")
    run_verification_and_convergence()
    run_electronic_study()
    run_transient_mechanisms()
    run_regime_map()
    run_pinhole_study()
    run_multilayer_study()
    run_literature_benchmarks()
    print(f"\n=== ALL DONE in {time.time() - t0:.1f} s ===")


if __name__ == "__main__":
    main()
