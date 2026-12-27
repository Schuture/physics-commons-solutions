#!/usr/bin/env python3
"""Unified physically based predictive model of buoyancy decay time tau for PC-012972.

Synthesizes:
1. Exact symbolic Robin-base conductive residence time tau_Robin(h_L, d, Bi)
   (analytical_theory.py).
2. 2D variable-viscosity Stokes patch-decay SSC speedup E_ssc(Ra_d) = tau_cond / tau_tail
   fitted on a SINGLE ambient-viscosity Rayleigh-number definition:
     Ra_d = rho_a * g * alpha * dT * d^3 / (kappa * eta_a)
   across stokes_patch2d_suite.csv (and cross-checked against basal-Robin/Dirichlet
   2D Stokes tests in stokes_patch2d_robin_test.csv).
3. Explicit structural sensitivity across FIVE SSC-to-Robin mappings (all using Ra_d(eta_a)):
     - 'mult_Bi'     : Bi_eff = Bi_bg * E_ssc                    (assumed basal-Biot multiplier)
     - 'div_tau'     : tau_T  = tau_Robin(hL, d, Bi_bg) / E_ssc  (direct cooling-rate / kappa_eff scaling)
     - 'parallel_top': 1/tau_T = 1/tau_Robin(Bi_bg) + (E_ssc - 1)/tau_Neu  (parallel top-SSC + basal-Robin)
     - 'add_Bi'      : Bi_eff = Bi_bg + (E_ssc - 1)              (additive convective Biot number)
     - 'no_ssc'      : E_ssc  = 1                                (purely conductive Robin base)
   Because multiplying Bi_bg by E_ssc yields zero SSC effect at Bi_bg = 0 (contradicting
   insulating-base 2D Stokes runs) and cannot be derived from insulating-base runs, all
   mappings onto the 1D Robin model are treated explicitly as structural assumptions.
4. 3D viscous gravity-current pancake thickness d(Q_B, eta_a, U, dT) blending Poiseuille
   (using plume channel viscosity eta_p = 0.2 * eta_a) and Couette limits, compared against
   lubrication3d_long.csv (and lubrication3d_long_divtau.csv if present).
5. Exact additive thermal + compositional partitioning:
     tau_eff = (1 - f_c) * tau_T + f_c * tau_C
6. Finite-age and growing-flux calibration bias:
     tau_app = int_0^{t_age} exp(-gamma t) f(t) dt
7. Monte Carlo uncertainty propagation (N = 20,000 + N = 5,000 / 40,000 convergence check)
   for swell classes, benchmark swells, and all 53 swells in Hoggard et al. (2020) Table 2.
"""
import argparse
import csv
import json
import os
import numpy as np
from scipy.optimize import minimize
from scipy.stats import spearmanr

from analytical_theory import tau_full_robin, q_top_fraction, MYR, KAPPA

YR = 365.25 * 86400.0
RHO_A = 3200.0
RHO_W = 1000.0
ALPHA = 3.0e-5
CP = 1250.0
G = 9.81
# Thermal heat flux conversion: Q_H (TW) = (Cp / alpha) * Q_B (Mg/s) * 1e3 / 1e12 = Q_B / 24
QB_MGS_TO_TW = (CP / ALPHA) * 1e3 / 1e12


def load_csv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def ffloat(x, default=np.nan):
    try:
        return float(x)
    except (TypeError, ValueError):
        return default


def rayleigh_ambient(d_m, dT, eta_a):
    """Single consistent Rayleigh-number definition across all solvers and synthesis:
    Ra_d = rho_a * g * alpha * dT * d^3 / (kappa * eta_a) built on ambient viscosity eta_a."""
    return (RHO_A * G * ALPHA * dT * (d_m**3)) / (KAPPA * eta_a)


def apply_ssc_mapping(hL_m, d_m, Bi_bg, E_ssc, mapping="mult_Bi"):
    """Map dimensionless SSC speedup factor E_ssc >= 1 onto the 1D Robin residence time."""
    if mapping == "mult_Bi":
        Bi_eff = Bi_bg * E_ssc
        tau_T = tau_full_robin(hL_m, d_m, Bi_eff)
        ftop = q_top_fraction(hL_m, d_m, Bi_eff)
    elif mapping == "div_tau":
        Bi_eff = Bi_bg
        tau_T = tau_full_robin(hL_m, d_m, Bi_bg) / E_ssc
        ftop = q_top_fraction(hL_m, d_m, Bi_bg)
    elif mapping == "parallel_top":
        Bi_eff = Bi_bg
        tau_bg = tau_full_robin(hL_m, d_m, Bi_bg)
        tau_neu = tau_full_robin(hL_m, d_m, 1e-12)
        tau_T = 1.0 / (1.0 / tau_bg + (E_ssc - 1.0) / tau_neu)
        # Top heat-loss fraction increases because the extra SSC channel exits through the lid
        f_top_bg = q_top_fraction(hL_m, d_m, Bi_bg)
        ftop = (f_top_bg / tau_bg + (E_ssc - 1.0) / tau_neu) * tau_T
    elif mapping == "add_Bi":
        Bi_eff = Bi_bg + (E_ssc - 1.0)
        tau_T = tau_full_robin(hL_m, d_m, Bi_eff)
        ftop = q_top_fraction(hL_m, d_m, Bi_eff)
    elif mapping == "no_ssc":
        Bi_eff = Bi_bg
        tau_T = tau_full_robin(hL_m, d_m, Bi_bg)
        ftop = q_top_fraction(hL_m, d_m, Bi_bg)
    else:
        raise ValueError(f"Unknown SSC mapping: {mapping}")
    return tau_T, ftop, Bi_eff


def _fit_power_law(ras, effs, log_rac_hi=4.5):
    def loss(params):
        log_rac, a = params
        if a < 0 or log_rac < 2.0 or log_rac > log_rac_hi:
            return 1e9
        rac = 10.0**log_rac
        pred = 1.0 + a * np.maximum(ras / rac - 1.0, 0.0)**(1.0 / 3.0)
        return float(np.sum((pred - effs)**2))

    res = minimize(loss, [np.log10(np.median(ras)), 0.8], method="Nelder-Mead",
                   options={"xatol": 1e-8, "fatol": 1e-10, "maxiter": 5000})
    rac_fit = 10.0**float(res.x[0])
    a_fit = float(res.x[1])
    pred = 1.0 + a_fit * np.maximum(ras / rac_fit - 1.0, 0.0)**(1.0 / 3.0)
    ss_res = float(np.sum((effs - pred)**2))
    ss_tot = float(np.sum((effs - np.mean(effs))**2))
    r2 = 1.0 - ss_res / max(ss_tot, 1e-12)
    rmse = float(np.sqrt(np.mean((effs - pred)**2)))
    return rac_fit, a_fit, r2, rmse, pred


def fit_ssc_law_from_stokes(stokes_rows):
    """Fit empirical SSC enhancement factor E_ssc = tau_cond / tau_tail = 1 + a * max(Ra_d/Ra_c - 1, 0)^(1/3)
    from the viscosity sweep (fixed hL=95, d0=70, U=4, b_T=20, bot_bc=neumann) using ambient eta_a."""
    visc_names = {"p_eta_1e21", "p_eta_3e20", "p_eta_1e20", "p_eta_3e19", "p_eta_1e19", "p_eta_5e18", "p_eta_3e18"}
    pts = []
    for r in stokes_rows:
        if r["name"] in visc_names:
            ra = ffloat(r["Ra_d"])
            tt = ffloat(r["tau_tail"])
            ws = ffloat(r["w_ssc_rms_mean"])
            tend = ffloat(r["t_end_myr"])
            if np.isfinite(ra) and np.isfinite(tt) and tt > 0:
                pts.append((r["name"], ra, tt, ws, ffloat(r["tau_K_int"]), ffloat(r["tau_hp_int"]), tend))
    pts.sort(key=lambda x: x[1])
    if len(pts) < 3:
        return {"Ra_c_fit": 1688.1, "a_fit_p13": 1.2898, "tau_cond_ref_myr": 552.0, "pts": [], "r2_enh": np.nan}

    tau_cond = pts[0][2]
    ras = np.array([x[1] for x in pts])
    effs = np.array([tau_cond / x[2] for x in pts])
    rac_fit, a_fit, r2, rmse, pred = _fit_power_law(ras, effs, log_rac_hi=4.5)

    # Verify refit invariance under 0.2 * eta_a (scales Ra_d and Ra_c identically by 5x, leaving Ra_d/Ra_c invariant)
    rac_p, a_p, r2_p, _, _ = _fit_power_law(5.0 * ras, effs, log_rac_hi=5.0)

    # Also fit 5-point equal t_end = 160 Myr subset
    pts160 = [x for x in pts if abs(x[6] - 160.0) < 1.0]
    ras160 = np.array([x[1] for x in pts160])
    effs160 = np.array([tau_cond / x[2] for x in pts160])
    rac160, a160, r2_160, rmse160, _ = _fit_power_law(ras160, effs160, log_rac_hi=4.5)

    return {
        "Ra_definition": "rho_a * g * alpha * dT * d^3 / (kappa * eta_a) [ambient viscosity eta_a]",
        "tau_cond_ref_myr": float(tau_cond),
        "Ra_c_fit": round(rac_fit, 1),
        "a_fit_p13": round(a_fit, 4),
        "r2_enh": round(r2, 4),
        "rmse_enh": round(rmse, 4),
        "refit_0p2eta_equivalence": {
            "Ra_c_fit_0p2eta": round(rac_p, 1),
            "ratio_Ra_c_to_ambient": round(rac_p / rac_fit, 6),
            "a_fit_0p2eta": round(a_p, 4),
            "r2_0p2eta": round(r2_p, 4),
        },
        "equal_tend160_5pt_fit": {
            "Ra_c_fit": round(rac160, 1),
            "a_fit_p13": round(a160, 4),
            "r2_enh": round(r2_160, 4),
            "rmse_enh": round(rmse160, 4),
        },
        "pts": [
            {"name": x[0], "Ra_d": round(x[1], 1), "t_end_myr": x[6], "tau_tail_myr": round(x[2], 2),
             "enh_obs": round(tau_cond / x[2], 3), "enh_fit": round(float(p), 3),
             "w_ssc_cmyr": round(x[3], 3), "tau_K_int": round(x[4], 2), "tau_hp_int": round(x[5], 2)}
            for x, p in zip(pts, pred)
        ],
    }


def predict_pancake_d_km(QB_mgs, eta_a, U_cmyr, dT_p, eta_p_ratio=0.2, cP=0.25, cU=0.75):
    """Predict 3D plume-head thickness d (km) from 2-layer lubrication Poiseuille-Couette balance.
    Uses hot plume channel viscosity eta_p = eta_p_ratio * eta_a in horizontal lubrication spreading
    (distinct from ambient viscosity eta_a used in Ra_d)."""
    QB = QB_mgs * 1e3  # kg/s
    drho = RHO_A * ALPHA * dT_p
    QV = QB / drho
    eta_p = eta_a * eta_p_ratio
    d_P = (eta_p * QV / (cP * G * drho))**0.25  # meters
    U = max(U_cmyr, 0.05) * 1e-2 / YR
    Pi = QB * G / (eta_a * U * U)
    d_eff = d_P * np.minimum(1.0, (Pi / (1.0 + Pi))**0.08)
    return d_eff / 1e3, d_P / 1e3, Pi


def predict_tau_analytical(hL_km, d_km, eta_a, dT_p, Bi_bg=1.5, Ra_c=1688.1, c_ssc=1.2898,
                           fc=0.0, tau_C_myr=150.0, t_age_myr=None, gamma_myr=0.0,
                           ssc_on=True, ssc_mapping="mult_Bi"):
    """Unified physically based prediction of tau (Myr) using ambient-viscosity Ra_d(eta_a)
    and an explicit SSC-to-Robin mapping assumption ('mult_Bi', 'div_tau', 'add_Bi', or 'no_ssc')."""
    d_m = d_km * 1e3
    hL_m = hL_km * 1e3
    Ra_d = rayleigh_ambient(d_m, dT_p, eta_a)
    if ssc_on and ssc_mapping != "no_ssc":
        E_ssc = 1.0 + c_ssc * np.maximum(Ra_d / Ra_c - 1.0, 0.0)**(1.0 / 3.0)
    else:
        E_ssc = 1.0
    tau_T, ftop, Bi_eff = apply_ssc_mapping(hL_m, d_m, Bi_bg, E_ssc, mapping=ssc_mapping)
    if gamma_myr != 0.0 or t_age_myr is not None:
        if t_age_myr is None:
            tau_T_app = tau_T / max(1.0 + gamma_myr * tau_T, 0.05)
        else:
            lam = gamma_myr + 1.0 / tau_T
            tau_T_app = t_age_myr if abs(lam) < 1e-9 else (1.0 - np.exp(-lam * t_age_myr)) / lam
    else:
        tau_T_app = tau_T
    tau_C_eff = min(tau_C_myr, t_age_myr) if t_age_myr is not None else tau_C_myr
    tau_eff = (1.0 - fc) * tau_T_app + fc * tau_C_eff
    return tau_eff, tau_T_app, tau_T, Bi_eff, Ra_d, E_ssc


def test_ssc_mappings_vs_stokes2d(stokes_rows, robin_rows, ssc_fit):
    """Direct diagnostic test of SSC mappings against insulating-base (Bi_bg=0) and
    basal-Robin/Dirichlet 2D Stokes runs at hL=95 km, d=70 km, dT=160 K."""
    rac = ssc_fit["Ra_c_fit"]
    a = ssc_fit["a_fit_p13"]
    bi0_table = []
    for eta in [1e21, 3e20, 1e20, 3e19, 1e19, 5e18, 3e18]:
        ra = float(rayleigh_ambient(70e3, 160.0, eta))
        e_ssc = 1.0 + a * max(ra / rac - 1.0, 0.0)**(1.0 / 3.0)
        row = {"eta_a": eta, "Ra_d": round(ra, 1), "E_ssc_fit": round(e_ssc, 3)}
        for m in ("mult_Bi", "div_tau", "parallel_top", "add_Bi"):
            t_val, _, _ = apply_ssc_mapping(95e3, 70e3, 1e-12, e_ssc, mapping=m)
            row[f"tau_Bi0_{m}_myr"] = round(float(t_val), 2)
            t_val2, _, _ = apply_ssc_mapping(95e3, 70e3, 2.0, e_ssc, mapping=m)
            row[f"tau_Bi2_{m}_myr"] = round(float(t_val2), 2)
        bi0_table.append(row)

    robin_summary = []
    for r in robin_rows:
        robin_summary.append({
            "name": r["name"],
            "H_km": ffloat(r["H_km"]),
            "bot_bc": r.get("bot_bc", ""),
            "Bi_bot": r.get("Bi_bot", ""),
            "eta_a": ffloat(r["eta_a"]),
            "Ra_d": round(ffloat(r["Ra_d"]), 1),
            "f_end": round(ffloat(r["f_end"]), 4),
            "tau_int": round(ffloat(r["tau_int"]), 2),
            "tau_extrap": round(ffloat(r["tau_extrap"]), 2),
            "tau_tail": round(ffloat(r["tau_tail"]), 2),
            "f_surf": round(ffloat(r["f_surf"]), 3) if np.isfinite(ffloat(r["f_surf"])) else None,
            "f_bot": round(ffloat(r["f_bot"]), 3) if np.isfinite(ffloat(r["f_bot"])) else None,
            "loss_surf_B0": round(ffloat(r.get("loss_surf_B0", np.nan)), 3) if np.isfinite(ffloat(r.get("loss_surf_B0", np.nan))) else None,
            "loss_bot_B0": round(ffloat(r.get("loss_bot_B0", np.nan)), 3) if np.isfinite(ffloat(r.get("loss_bot_B0", np.nan))) else None,
            "w_ssc_rms_mean": round(ffloat(r["w_ssc_rms_mean"]), 4),
            "cons_err": ffloat(r["cons_err"]),
        })
    return {
        "analytical_Bi0_test_hL95_d70": bi0_table,
        "stokes2d_basal_bc_test": robin_summary,
    }


def validate_against_3d(lub_rows, ssc_fit, default_mapping="mult_Bi"):
    """Compare unified 1D analytical reduction (zero extra free params) against 3D lubrication runs,
    using the exact same ambient-viscosity Ra_d(eta_a), Bi_bg, Ra_c, c_ssc, and ssc_mode."""
    out = []
    errs = []
    errs_dp = []
    d_errs = []
    for r in lub_rows:
        if r["name"].startswith("conv3d_"):
            continue
        name = r["name"]
        eta_a = ffloat(r["eta_a"])
        U = ffloat(r["U_cmyr"])
        QB = ffloat(r["QB_mgs"])
        dT = ffloat(r["dT_p"])
        fc = ffloat(r["fc"])
        ssc_on = r["ssc_on"] in ("True", "1", True)
        ssc_mode = r.get("ssc_mode", default_mapping) or default_mapping
        Bi_bg = ffloat(r.get("Bi_bg", 1.5), 1.5)
        Ra_c = ffloat(r.get("Ra_c", ssc_fit["Ra_c_fit"]), ssc_fit["Ra_c_fit"])
        c_ssc = ffloat(r.get("c_ssc", ssc_fit["a_fit_p13"]), ssc_fit["a_fit_p13"])
        is_ridge = r["mode"] == "ridge"
        cont = r["cont_hL_km"]
        if is_ridge:
            hL_km = min(110.0, 11.2 * np.sqrt(20.0))
        elif cont != "":
            hL_km = ffloat(cont)
        else:
            age = ffloat(r["age_myr"]) + 20.0
            hL_km = min(120.0, 11.2 * np.sqrt(age))

        d_obs = ffloat(r["d_eff_km"])
        tau_obs = ffloat(r["tau_3d"])
        d_pred, _, _ = predict_pancake_d_km(QB, eta_a, U, dT, eta_p_ratio=0.2)
        gam = (np.log(2.5) / 70.0) if r["growth_mode"] == "grow_2p5x" else 0.0
        tage = ffloat(r["t_end_myr"])

        tau_pred_dp, _, _, _, _, _ = predict_tau_analytical(
            hL_km, d_pred, eta_a, dT, Bi_bg=Bi_bg, Ra_c=Ra_c, c_ssc=c_ssc,
            fc=fc, tau_C_myr=150.0, t_age_myr=tage, gamma_myr=gam,
            ssc_on=ssc_on, ssc_mapping=ssc_mode
        )
        tau_pred_do, _, _, _, _, _ = predict_tau_analytical(
            hL_km, d_obs, eta_a, dT, Bi_bg=Bi_bg, Ra_c=Ra_c, c_ssc=c_ssc,
            fc=fc, tau_C_myr=150.0, t_age_myr=tage, gamma_myr=gam,
            ssc_on=ssc_on, ssc_mapping=ssc_mode
        )
        rel_err_do = (tau_pred_do - tau_obs) / tau_obs
        rel_err_dp = (tau_pred_dp - tau_obs) / tau_obs
        errs.append(rel_err_do)
        errs_dp.append(rel_err_dp)
        d_errs.append((d_pred - d_obs) / d_obs)
        f_exit = ffloat(r.get("f_exit", np.nan))
        out.append({
            "name": name, "ssc_mode": ssc_mode, "tau_3d_obs": round(tau_obs, 2),
            "tau_ana_dobs": round(tau_pred_do, 2), "rel_err_dobs": round(rel_err_do, 3),
            "tau_ana_dpred": round(tau_pred_dp, 2), "rel_err_dpred": round(rel_err_dp, 3),
            "d_3d_obs_km": round(d_obs, 1), "d_pred_km": round(d_pred, 1),
            "f_exit": round(f_exit, 3) if np.isfinite(f_exit) else "",
            "beta_u": round(ffloat(r["beta_u"]), 2),
        })
    return {
        "cases": out,
        "mape_dobs": round(float(np.mean(np.abs(errs))), 3),
        "bias_dobs": round(float(np.mean(errs)), 3),
        "mape_dpred": round(float(np.mean(np.abs(errs_dp))), 3),
        "bias_dpred": round(float(np.mean(errs_dp)), 3),
        "rmse_d_frac": round(float(np.sqrt(np.mean(np.array(d_errs)**2))), 3),
    }


def mc_sample_tau(n_mc, rng, hL_lo, hL_hi, d_lo, d_hi, log_eta_lo, log_eta_hi,
                  dT_lo, dT_hi, Bi_bg_lo, Bi_bg_hi, fc_lo, fc_hi, tau_C_lo, tau_C_hi,
                  c_ssc_lo=0.22, c_ssc_hi=1.42, Ra_c_lo=1182.0, Ra_c_hi=2363.0,
                  t_age=None, gamma_lo=0.0, gamma_hi=0.0, ssc_mapping="mult_Bi"):
    hL = rng.uniform(hL_lo, hL_hi, n_mc)
    d = rng.uniform(d_lo, d_hi, n_mc)
    eta_a = 10.0**rng.uniform(log_eta_lo, log_eta_hi, n_mc)
    dT = rng.uniform(dT_lo, dT_hi, n_mc)
    Bi_bg = 10.0**rng.uniform(np.log10(Bi_bg_lo), np.log10(Bi_bg_hi), n_mc)
    fc = rng.uniform(fc_lo, fc_hi, n_mc)
    tau_C = rng.uniform(tau_C_lo, tau_C_hi, n_mc)
    c_ssc = rng.uniform(c_ssc_lo, c_ssc_hi, n_mc)
    Ra_c = rng.uniform(Ra_c_lo, Ra_c_hi, n_mc)
    gam = rng.uniform(gamma_lo, gamma_hi, n_mc)

    # Consistent ambient-viscosity Rayleigh number Ra_d(eta_a)
    Ra_d = rayleigh_ambient(d * 1e3, dT, eta_a)
    if ssc_mapping == "no_ssc":
        E_ssc = np.ones(n_mc)
    else:
        E_ssc = 1.0 + c_ssc * np.maximum(Ra_d / Ra_c - 1.0, 0.0)**(1.0 / 3.0)
    tau_T, ftop, _ = apply_ssc_mapping(hL * 1e3, d * 1e3, Bi_bg, E_ssc, mapping=ssc_mapping)
    if t_age is not None or gamma_hi > 0:
        if t_age is None:
            tau_T_app = tau_T / np.maximum(1.0 + gam * tau_T, 0.05)
        else:
            lam = gam + 1.0 / tau_T
            tau_T_app = np.where(np.abs(lam) < 1e-9, t_age, (1.0 - np.exp(-lam * t_age)) / lam)
    else:
        tau_T_app = tau_T
    tau_C_eff = np.minimum(tau_C, t_age) if t_age is not None else tau_C
    tau_eff = (1.0 - fc) * tau_T_app + fc * tau_C_eff
    return tau_eff, tau_T, ftop, E_ssc


def summarize(arr):
    q = np.percentile(arr, [2.5, 16, 50, 84, 97.5])
    return {"p50": round(float(q[2]), 2), "p16": round(float(q[1]), 2), "p84": round(float(q[3]), 2),
            "p2p5": round(float(q[0]), 2), "p97p5": round(float(q[4]), 2),
            "p_in_35_55": round(float(np.mean((arr >= 35.0) & (arr <= 55.0))), 3),
            "p_gt_45": round(float(np.mean(arr > 45.0)), 3)}


def get_priors_from_fit(ssc_fit):
    a_st = ssc_fit.get("a_fit_p13", 1.2898)
    c_lo = round(min(0.22, 0.6 * a_st), 2)
    c_hi = round(max(0.55, 1.1 * a_st), 2)
    rac_st = ssc_fit.get("Ra_c_fit", 1688.1)
    rac_lo = round(max(400.0, 0.7 * rac_st), 0)
    rac_hi = round(max(1200.0, 1.4 * rac_st), 0)
    return c_lo, c_hi, rac_lo, rac_hi


def run_benchmark_and_class_mc(ssc_fit, n_mc=20000, seed=42, ssc_mapping="mult_Bi"):
    rng = np.random.default_rng(seed)
    c_lo, c_hi, rac_lo, rac_hi = get_priors_from_fit(ssc_fit)
    classes = {
        "on_ridge_thermal":       dict(hL=(5, 30),    d=(60, 115), log_eta=(19.0, 19.8), dT=(120, 200), Bi=(1.0, 5.0), fc=(0.0, 0.0),  tauC=(80, 180)),
        "on_ridge_comp":          dict(hL=(5, 30),    d=(55, 110), log_eta=(19.0, 19.8), dT=(120, 200), Bi=(1.0, 5.0), fc=(0.20, 0.45), tauC=(80, 180)),
        "near_ridge_thermal":     dict(hL=(18, 55),   d=(50, 95),  log_eta=(19.0, 19.9), dT=(120, 190), Bi=(1.0, 5.0), fc=(0.0, 0.0),  tauC=(80, 160)),
        "young_ocean_lt20Myr":    dict(hL=(25, 55),   d=(50, 95),  log_eta=(19.0, 19.9), dT=(120, 190), Bi=(1.0, 5.0), fc=(0.0, 0.20), tauC=(80, 160)),
        "old_ocean_gt50Myr_fast": dict(hL=(85, 115),  d=(45, 80),  log_eta=(19.0, 20.0), dT=(120, 190), Bi=(1.0, 5.0), fc=(0.0, 0.25), tauC=(70, 140)),
        "old_ocean_gt50Myr_slow": dict(hL=(90, 120),  d=(65, 105), log_eta=(19.0, 20.0), dT=(120, 190), Bi=(1.0, 5.0), fc=(0.0, 0.25), tauC=(100, 200)),
        "old_ocean_thermal_only": dict(hL=(85, 115),  d=(45, 80),  log_eta=(19.0, 20.0), dT=(120, 190), Bi=(1.0, 5.0), fc=(0.0, 0.0),  tauC=(80, 160)),
        "old_ocean_comp50":       dict(hL=(85, 115),  d=(45, 80),  log_eta=(19.0, 20.0), dT=(120, 190), Bi=(1.0, 5.0), fc=(0.45, 0.55), tauC=(100, 200)),
        "old_ocean_comp_pure":    dict(hL=(85, 115),  d=(45, 80),  log_eta=(19.0, 20.0), dT=(120, 190), Bi=(1.0, 5.0), fc=(0.90, 1.00), tauC=(100, 200)),
        "cont_mobile_magmatic":   dict(hL=(80, 140),  d=(55, 95),  log_eta=(19.0, 20.0), dT=(120, 190), Bi=(1.0, 5.0), fc=(0.0, 0.20), tauC=(120, 250)),
        "cont_craton_amagmatic":  dict(hL=(140, 230), d=(55, 95),  log_eta=(19.0, 20.0), dT=(100, 180), Bi=(1.0, 5.0), fc=(0.0, 0.0),  tauC=(150, 300)),
    }
    class_res = {}
    for k, p in classes.items():
        tau, _, ftop, nu = mc_sample_tau(
            n_mc, rng, p["hL"][0], p["hL"][1], p["d"][0], p["d"][1],
            p["log_eta"][0], p["log_eta"][1], p["dT"][0], p["dT"][1],
            p["Bi"][0], p["Bi"][1], p["fc"][0], p["fc"][1], p["tauC"][0], p["tauC"][1],
            c_ssc_lo=c_lo, c_ssc_hi=c_hi, Ra_c_lo=rac_lo, Ra_c_hi=rac_hi,
            ssc_mapping=ssc_mapping
        )
        s = summarize(tau)
        s["f_top_p50"] = round(float(np.median(ftop)), 3)
        s["E_ssc_p50"] = round(float(np.median(nu)), 2)
        s["holds_45"] = "holds" if (s["p16"] <= 45.0 <= s["p84"]) else ("marginal" if (s["p2p5"] <= 45.0 <= s["p97p5"]) else "fails")
        class_res[k] = s

    benchmarks = {
        "Iceland_thermal": dict(hL=(5, 25), d=(70, 125), log_eta=(18.8, 19.6), dT=(80, 160), Bi=(1.0, 5.0), fc=(0.0, 0.0), tauC=(80, 150), t_age=60.0),
        "Iceland_th_plus_comp": dict(hL=(5, 25), d=(70, 125), log_eta=(18.8, 19.6), dT=(80, 160), Bi=(1.0, 5.0), fc=(0.15, 0.35), tauC=(80, 150), t_age=60.0),
        "Hawaii_steady_thermal": dict(hL=(85, 110), d=(50, 78), log_eta=(19.0, 19.8), dT=(130, 190), Bi=(1.0, 5.0), fc=(0.0, 0.0), tauC=(80, 140), t_age=None),
        "Hawaii_steady_comp25": dict(hL=(85, 110), d=(50, 78), log_eta=(19.0, 19.8), dT=(130, 190), Bi=(1.0, 5.0), fc=(0.20, 0.30), tauC=(80, 140), t_age=None),
        "Hawaii_grow2p5x_70Myr": dict(hL=(85, 110), d=(50, 78), log_eta=(19.0, 19.8), dT=(130, 190), Bi=(1.0, 5.0), fc=(0.0, 0.25), tauC=(80, 140),
                                      t_age=70.0, gam=(np.log(2.0)/70.0, np.log(3.0)/70.0)),
        "Hawaii_lowEta_SSC": dict(hL=(85, 105), d=(45, 65), log_eta=(18.3, 18.8), dT=(150, 220), Bi=(2.0, 8.0), fc=(0.0, 0.0), tauC=(80, 140), t_age=None),
        "Louisville_weak": dict(hL=(80, 105), d=(35, 55), log_eta=(19.0, 20.0), dT=(110, 170), Bi=(1.0, 5.0), fc=(0.0, 0.15), tauC=(70, 130), t_age=75.0),
        "CapeVerde_slow_old": dict(hL=(95, 125), d=(65, 100), log_eta=(19.0, 20.0), dT=(130, 190), Bi=(1.0, 5.0), fc=(0.0, 0.20), tauC=(100, 200), t_age=None),
    }
    bench_res = {}
    for k, p in benchmarks.items():
        g0, g1 = p.get("gam", (0.0, 0.0))
        tau, _, ftop, nu = mc_sample_tau(
            n_mc, rng, p["hL"][0], p["hL"][1], p["d"][0], p["d"][1],
            p["log_eta"][0], p["log_eta"][1], p["dT"][0], p["dT"][1],
            p["Bi"][0], p["Bi"][1], p["fc"][0], p["fc"][1], p["tauC"][0], p["tauC"][1],
            c_ssc_lo=c_lo, c_ssc_hi=c_hi, Ra_c_lo=rac_lo, Ra_c_hi=rac_hi,
            t_age=p["t_age"], gamma_lo=g0, gamma_hi=g1, ssc_mapping=ssc_mapping
        )
        s = summarize(tau)
        s["f_top_p50"] = round(float(np.median(ftop)), 3)
        s["E_ssc_p50"] = round(float(np.median(nu)), 2)
        bench_res[k] = s

    return class_res, bench_res


def run_bi_ablation(ssc_fit):
    """Structural sensitivity to Bi_bg using consistent ambient-viscosity Ra_d(eta_a)
    and Stokes-fitted (Ra_c, a) at eta_a = 1e19 Pa s (supercritical SSC) and 3e19 Pa s."""
    rac = ssc_fit["Ra_c_fit"]
    a = ssc_fit["a_fit_p13"]
    ablation = {}
    for eta_lbl, eta in [("eta_3e19", 3e19), ("eta_1e19", 1e19)]:
        rows = []
        for bi_val in [1e-12, 0.2, 0.5, 1.0, 2.0, 5.0, 1e6]:
            lbl = "0" if bi_val < 1e-6 else ("inf" if bi_val > 1e5 else str(bi_val))
            entry = {"Bi_bg": lbl}
            for clbl, hL, d in [("on_ridge", 15, 85), ("old_ocean", 95, 60), ("craton", 180, 70)]:
                for m in ("no_ssc", "mult_Bi", "div_tau", "parallel_top", "add_Bi"):
                    t_val = predict_tau_analytical(
                        hL, d, eta, 160.0, Bi_bg=bi_val, Ra_c=rac, c_ssc=a,
                        ssc_on=(m != "no_ssc"), ssc_mapping=m
                    )[0]
                    entry[f"{clbl}_{m}"] = round(float(t_val), 1)
            rows.append(entry)
        ablation[eta_lbl] = rows
    return ablation


def evaluate_global_catalog(cat_rows, ssc_fit, n_mc=20000, seed=123, ssc_mapping="mult_Bi",
                            c_ssc_override=None, Bi_bg_override=None, fc_zero=False):
    """Apply predictive tau(hL, d, eta_a, ...) across all 53 Hoggard (2020) swells."""
    rng = np.random.default_rng(seed)
    c_lo, c_hi, rac_lo, rac_hi = get_priors_from_fit(ssc_fit)
    class_d = {
        "on_ridge": (60, 110), "near_ridge": (45, 90),
        "ocean_young": (45, 85), "ocean_int": (50, 90), "ocean_old": (50, 90),
        "cont_rift_mag": (60, 105), "cont_margin": (50, 85),
        "cont_mag": (55, 95), "cont_amagmatic": (55, 95),
    }
    per_swell = []
    tot_mag_h20 = 0.0
    tot_ama_h20 = 0.0
    if Bi_bg_override is not None:
        Bi_bg_g = np.full(n_mc, float(Bi_bg_override))
    else:
        Bi_bg_g = 10.0**rng.uniform(np.log10(1.0), np.log10(5.0), n_mc)
    if c_ssc_override is not None:
        c_ssc_g = np.full(n_mc, float(c_ssc_override))
    else:
        c_ssc_g = rng.uniform(c_lo, c_hi, n_mc)
    Ra_c_g = rng.uniform(rac_lo, rac_hi, n_mc)
    sum_mag = np.zeros(n_mc)
    sum_ama = np.zeros(n_mc)

    for r in cat_rows:
        qb_h20 = ffloat(r["QB_hoggard2020_mgs"])
        sclass = r["swell_class"]
        if not np.isfinite(qb_h20):
            continue
        is_ama = (sclass == "cont_amagmatic")
        if is_ama:
            tot_ama_h20 += qb_h20
        else:
            tot_mag_h20 += qb_h20
        hL_lo, hL_hi = ffloat(r["hL_lo_km"]), ffloat(r["hL_hi_km"])
        d_lo, d_hi = class_d[sclass]
        qb_scale = float(np.clip((qb_h20 / 1.5)**0.20, 0.75, 1.30))
        d_lo_s, d_hi_s = d_lo * qb_scale, d_hi * qb_scale
        fc_hi = 0.0 if fc_zero else (0.25 if (not is_ama and sclass in ("on_ridge", "ocean_old", "ocean_young", "ocean_int")) else (0.15 if not is_ama else 0.0))

        hL = rng.uniform(hL_lo, hL_hi, n_mc)
        d = rng.uniform(d_lo_s, d_hi_s, n_mc)
        eta_a = 10.0**rng.uniform(19.0, 20.0, n_mc)
        dT = rng.uniform(120.0, 190.0, n_mc) if not is_ama else rng.uniform(100.0, 175.0, n_mc)
        fc = rng.uniform(0.0, fc_hi, n_mc)
        tau_C = rng.uniform(90.0, 180.0, n_mc)

        # Single consistent Rayleigh number built on ambient viscosity eta_a
        Ra_d = rayleigh_ambient(d * 1e3, dT, eta_a)
        E_ssc = 1.0 + c_ssc_g * np.maximum(Ra_d / Ra_c_g - 1.0, 0.0)**(1.0 / 3.0)
        tau_T, _, _ = apply_ssc_mapping(hL * 1e3, d * 1e3, Bi_bg_g, E_ssc, mapping=ssc_mapping)
        tau = (1.0 - fc) * tau_T + fc * tau_C

        qb_rev = qb_h20 * (45.0 / tau)
        if is_ama:
            sum_ama += qb_rev
        else:
            sum_mag += qb_rev

        st = summarize(tau)
        sq = np.percentile(qb_rev, [16, 50, 84])
        per_swell.append({
            "name": r["name"], "swell_class": sclass, "is_continental": int(r["is_continental"]),
            "hL_est_km": r["hL_est_km"], "QB_H20_mgs": qb_h20,
            "tau_p50": st["p50"], "tau_p16": st["p16"], "tau_p84": st["p84"],
            "QB_rev_p50": round(float(sq[1]), 2), "QB_rev_p16": round(float(sq[0]), 2), "QB_rev_p84": round(float(sq[2]), 2),
            "ratio_QB_rev_to_H20": round(float(sq[1] / qb_h20), 2),
            "p_tau_gt_45": st["p_gt_45"],
        })

    # Observational ratio test: tau_implied_KA = 45 * (QB_H20 / QB_KA_geom) vs U_impl_hs3_mmyr
    obs_pairs = []
    for r in cat_rows:
        u = ffloat(r["U_impl_hs3_mmyr"])
        tka = ffloat(r["tau_vs_ka_geom_myr"])
        qb = ffloat(r["QB_hoggard2020_mgs"])
        bg = ffloat(r["QB_ka2014_geom_mgs"])
        if np.isfinite(u) and np.isfinite(tka) and u > 0 and tka > 0 and qb > 0.1 and bg > 0.05:
            obs_pairs.append((r["name"], r["swell_class"], u, tka, int(r["is_continental"]), ffloat(r["hL_est_km"])))
    us = np.array([x[2] for x in obs_pairs])
    tkas = np.array([x[3] for x in obs_pairs])
    sl, _ = np.polyfit(np.log10(us), np.log10(tkas), 1)
    rho_sp, p_sp = spearmanr(us, tkas)

    om = np.array([x[4] == 0 and x[0] != "Easter" for x in obs_pairs])
    sl_oc, _ = np.polyfit(np.log10(us[om]), np.log10(tkas[om]), 1)
    rho_oc, p_oc = spearmanr(us[om], tkas[om])

    sm = np.percentile(sum_mag, [2.5, 16, 50, 84, 97.5])
    sa = np.percentile(sum_ama, [2.5, 16, 50, 84, 97.5])
    st_tot = np.percentile(sum_mag + sum_ama, [2.5, 16, 50, 84, 97.5])
    return per_swell, {
        "ssc_mapping": ssc_mapping,
        "n_swells_active": len(per_swell),
        "H20_mag_QB_mgs": round(tot_mag_h20, 2),
        "H20_mag_QH_TW": round(tot_mag_h20 * QB_MGS_TO_TW, 2),
        "H20_5ama_QB_mgs": round(tot_ama_h20, 2),
        "rev_mag_QB_mgs": {"p50": round(float(sm[2]), 2), "p16": round(float(sm[1]), 2), "p84": round(float(sm[3]), 2),
                           "p2p5": round(float(sm[0]), 2), "p97p5": round(float(sm[4]), 2)},
        "rev_mag_QH_TW": {"p50": round(float(sm[2] * QB_MGS_TO_TW), 2), "p16": round(float(sm[1] * QB_MGS_TO_TW), 2),
                          "p84": round(float(sm[3] * QB_MGS_TO_TW), 2)},
        "rev_5ama_QB_mgs": {"p50": round(float(sa[2]), 2), "p16": round(float(sa[1]), 2), "p84": round(float(sa[3]), 2)},
        "rev_53_QB_mgs": {"p50": round(float(st_tot[2]), 2), "p16": round(float(st_tot[1]), 2), "p84": round(float(st_tot[3]), 2)},
        "obs_ratio_test": {
            "n_all": len(obs_pairs), "loglog_slope_U_all": round(float(sl), 3),
            "spearman_rho_all": round(float(rho_sp), 3), "spearman_p_all": float(f"{p_sp:.2e}"),
            "n_ocean_noEaster": int(np.sum(om)), "loglog_slope_U_ocean": round(float(sl_oc), 3),
            "spearman_rho_ocean": round(float(rho_oc), 3), "spearman_p_ocean": float(f"{p_oc:.2e}"),
            "median_tau_KA_fast_gt40": round(float(np.median(tkas[us >= 40])), 1),
            "median_tau_KA_slow_lt20": round(float(np.median(tkas[us < 20])), 1),
        },
        "mc_check": {"n_mc": n_mc},
    }


def main():
    ap = argparse.ArgumentParser()
    default_dd = os.path.normpath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data"))
    ap.add_argument("--datadir", default=default_dd)
    args = ap.parse_args()
    dd = args.datadir

    stokes_rows = load_csv(os.path.join(dd, "stokes_patch2d_suite.csv"))
    robin_path = os.path.join(dd, "stokes_patch2d_robin_test.csv")
    robin_rows = load_csv(robin_path) if os.path.exists(robin_path) else []
    lub_rows = load_csv(os.path.join(dd, "lubrication3d_long.csv"))
    lub_div_path = os.path.join(dd, "lubrication3d_long_divtau.csv")
    lub_div_rows = load_csv(lub_div_path) if os.path.exists(lub_div_path) else []
    cat_rows = load_csv(os.path.join(dd, "swells_catalog.csv"))

    ssc_fit = fit_ssc_law_from_stokes(stokes_rows)
    mapping_test = test_ssc_mappings_vs_stokes2d(stokes_rows, robin_rows, ssc_fit)
    val_3d = validate_against_3d(lub_rows, ssc_fit, default_mapping="mult_Bi")
    val_3d_div = validate_against_3d(lub_div_rows, ssc_fit, default_mapping="div_tau") if lub_div_rows else None
    bi_ablation = run_bi_ablation(ssc_fit)

    # Run FULL class, benchmark, and 53-swell global MC across ALL FIVE SSC mappings (all with Ra_d(eta_a)!)
    mappings = ["mult_Bi", "div_tau", "parallel_top", "add_Bi", "no_ssc"]
    class_by_map = {}
    bench_by_map = {}
    global_by_map = {}
    per_swell_by_map = {}
    for m in mappings:
        cr, br = run_benchmark_and_class_mc(ssc_fit, n_mc=20000, seed=42, ssc_mapping=m)
        ps, gr = evaluate_global_catalog(cat_rows, ssc_fit, n_mc=20000, seed=123, ssc_mapping=m)
        class_by_map[m] = cr
        bench_by_map[m] = br
        global_by_map[m] = gr
        per_swell_by_map[m] = ps

    # Sensitivity checks (c_ssc, Bi_bg, fc=0) for both mult_Bi and div_tau
    flux_sensitivity = {}
    for m in ("mult_Bi", "div_tau"):
        _, g_c022 = evaluate_global_catalog(cat_rows, ssc_fit, n_mc=20000, seed=123, ssc_mapping=m, c_ssc_override=0.22)
        _, g_c129 = evaluate_global_catalog(cat_rows, ssc_fit, n_mc=20000, seed=123, ssc_mapping=m, c_ssc_override=ssc_fit["a_fit_p13"])
        _, g_bi1 = evaluate_global_catalog(cat_rows, ssc_fit, n_mc=20000, seed=123, ssc_mapping=m, Bi_bg_override=1.0)
        _, g_bi5 = evaluate_global_catalog(cat_rows, ssc_fit, n_mc=20000, seed=123, ssc_mapping=m, Bi_bg_override=5.0)
        _, g_fc0 = evaluate_global_catalog(cat_rows, ssc_fit, n_mc=20000, seed=123, ssc_mapping=m, fc_zero=True)
        flux_sensitivity[m] = {
            "c_ssc_0p22_mag_p50": g_c022["rev_mag_QB_mgs"]["p50"],
            "c_ssc_1p29_mag_p50": g_c129["rev_mag_QB_mgs"]["p50"],
            "Bi_bg_1_mag_p50": g_bi1["rev_mag_QB_mgs"]["p50"],
            "Bi_bg_5_mag_p50": g_bi5["rev_mag_QB_mgs"]["p50"],
            "fc_0_mag_p50": g_fc0["rev_mag_QB_mgs"]["p50"],
        }

    # MC convergence check for both mult_Bi and div_tau
    mc_conv = {}
    for m in ("mult_Bi", "div_tau"):
        mc_conv[m] = {}
        for n in [5000, 20000, 40000]:
            _, g = evaluate_global_catalog(cat_rows, ssc_fit, n_mc=n, seed=123, ssc_mapping=m)
            mc_conv[m][str(n)] = {
                "rev_mag_p50": g["rev_mag_QB_mgs"]["p50"],
                "rev_mag_p16": g["rev_mag_QB_mgs"]["p16"],
                "rev_mag_p84": g["rev_mag_QB_mgs"]["p84"],
                "rev_5ama_p50": g["rev_5ama_QB_mgs"]["p50"],
            }

    # Combine mult_Bi and div_tau per-swell columns cleanly in swells_revised.csv
    combined_swells = []
    for r_mb, r_dt in zip(per_swell_by_map["mult_Bi"], per_swell_by_map["div_tau"]):
        row = dict(r_mb)
        row["tau_divtau_p50"] = r_dt["tau_p50"]
        row["tau_divtau_p16"] = r_dt["tau_p16"]
        row["tau_divtau_p84"] = r_dt["tau_p84"]
        row["QB_divtau_p50"] = r_dt["QB_rev_p50"]
        row["QB_divtau_p16"] = r_dt["QB_rev_p16"]
        row["QB_divtau_p84"] = r_dt["QB_rev_p84"]
        combined_swells.append(row)

    summary = {
        "ssc_fit_from_stokes2d": ssc_fit,
        "ssc_mapping_test_vs_stokes2d": mapping_test,
        "validation_vs_lubrication3d": val_3d,
        "validation_vs_lubrication3d_divtau": val_3d_div,
        "class_predictions_by_mapping_myr": class_by_map,
        "benchmark_swells_by_mapping_myr": bench_by_map,
        "global_53_swells_by_mapping": global_by_map,
        # Top-level convenience mirrors (mult_Bi with consistent Ra_d(eta_a))
        "class_predictions_myr": class_by_map["mult_Bi"],
        "benchmark_swells_myr": bench_by_map["mult_Bi"],
        "global_53_swells": global_by_map["mult_Bi"],
        "Bi_bg_ablation_myr": bi_ablation,
        "flux_sensitivity": flux_sensitivity,
        "mc_convergence": mc_conv,
    }
    with open(os.path.join(dd, "synthesis_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    with open(os.path.join(dd, "swells_revised.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(combined_swells[0].keys()))
        w.writeheader(); w.writerows(combined_swells)

    print("=== SSC LAW FROM 2D STOKES (ambient viscosity eta_a) ===")
    print(f"  tau_cond_ref={ssc_fit['tau_cond_ref_myr']:.1f} Myr, Ra_c={ssc_fit['Ra_c_fit']}, "
          f"a={ssc_fit['a_fit_p13']}, R^2={ssc_fit['r2_enh']}, RMSE={ssc_fit['rmse_enh']}")
    print(f"  0.2*eta_a refit equivalence: Ra_c_p={ssc_fit['refit_0p2eta_equivalence']['Ra_c_fit_0p2eta']} "
          f"(ratio={ssc_fit['refit_0p2eta_equivalence']['ratio_Ra_c_to_ambient']}x), a={ssc_fit['refit_0p2eta_equivalence']['a_fit_0p2eta']}")
    print("=== 3D LUBRICATION vs 1D ANALYTICAL REDUCTION ===")
    print(f"  mult_Bi: MAPE(d_obs)={val_3d['mape_dobs']:.3f}, bias={val_3d['bias_dobs']:+.3f}, MAPE(d_pred)={val_3d['mape_dpred']:.3f}")
    if val_3d_div:
        print(f"  div_tau: MAPE(d_obs)={val_3d_div['mape_dobs']:.3f}, bias={val_3d_div['bias_dobs']:+.3f}, MAPE(d_pred)={val_3d_div['mape_dpred']:.3f}")
    print("\n=== CLASS PREDICTIONS ACROSS ALL 5 SSC MAPPINGS (consistent Ra_d(eta_a)) ===")
    header = f"  {'Class':<24s} | " + " | ".join(f"{m:>19s}" for m in mappings)
    print(header)
    for k in class_by_map["mult_Bi"]:
        cols = []
        for m in mappings:
            v = class_by_map[m][k]
            cols.append(f"{v['p50']:5.1f}[{v['p16']:3.0f},{v['p84']:3.0f}] {v['holds_45'][0].upper()}")
        print(f"  {k:<24s} | " + " | ".join(f"{c:>19s}" for c in cols))
    print("\n=== GLOBAL FLUXES ACROSS ALL 5 MAPPINGS (vs Hoggard 46.18 mag / 6.16 ama) ===")
    for m in mappings:
        g = global_by_map[m]
        rm, ra, rt = g["rev_mag_QB_mgs"], g["rev_5ama_QB_mgs"], g["rev_53_QB_mgs"]
        print(f"  {m:<8s}: mag={rm['p50']:5.2f} [{rm['p16']:5.2f}, {rm['p84']:5.2f}] Mg/s ({g['rev_mag_QH_TW']['p50']:.2f} TW) | "
              f"5ama={ra['p50']:4.2f} [{ra['p16']:4.2f}, {ra['p84']:4.2f}] | all48={rt['p50']:5.2f} [{rt['p16']:5.2f}, {rt['p84']:5.2f}]")


if __name__ == "__main__":
    main()
