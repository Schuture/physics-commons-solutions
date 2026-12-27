"""
Fixed-SED hadronic-fraction sweep across blazar classes, states (quiescent vs flaring),
and gamma-ray emission mechanisms (hybrid p-gamma+BH, proton-synchrotron, gamma-opaque core).

Answers the open question of PC-008604 directly:
  Holding the observed 0.1-100 GeV gamma-ray flux fixed (via bisection on L_e),
  we sweep proton power L_p so f_{had,GeV} spans [0, 1] and compute exact
  self-consistent curves of:
    (L_nu / L_GeV, L_CR_esc / L_GeV, L_X / L_GeV, L_MeV / L_GeV,
     tau_gg(E), P_jet / L_Edd, R_{EM/nu}, zeta_cas)
  plus SED goodness-of-fit indicators relative to the fixed anchor state
  and direct checks of the exact analytic calorimetric bounds.

Outputs:
  submission/PC-008604/sweep_results.csv
  submission/PC-008604/sweep_summary.json
  submission/PC-008604/sweep_representative_seds.npz
"""

import json
import math
import os
import sys
import time
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)

import microphysics as mp
import lephad_solver as ls


def build_states(df):
    def get_row(name):
        return df[df["Association"] == name].iloc[0]

    r_3c = get_row("3C 279")
    r_2345 = get_row("PKS 2345-16")
    r_0426 = get_row("PKS 0426-380")
    r_421 = get_row("Mkn 421")

    states = []
    # 1. FSRQ quiescent (3C 279 average)
    states.append({
        "state_id": "FSRQ_Q_3C279", "class": "FSRQ", "activity": "quiescent",
        "base": ls.BlazarParams(
            name="3C 279", blazar_class="FSRQ", z=float(r_3c["Redshift"]),
            R_blob=float(r_3c["Blob Radius Best Fit"]), B=float(r_3c["B-Field Best Fit"]),
            Gamma_b=float(r_3c["Bulk Lorentz Best Fit"]), delta_D=float(r_3c["Bulk Lorentz Best Fit"]),
            M_BH=float(r_3c["Black Hole Mass"]), L_disk=float(r_3c["Disk Luminosity"]),
            R_diss=float(r_3c["Dissipation Radius Best Fit"]),
            L_e=float(r_3c["Electron Luminosity Best Fit"]),
            gamma_e_min=float(r_3c["Electron Min Lorentz Factor Best Fit"]),
            gamma_e_max=float(r_3c["Electron Max Lorentz Factor Best Fit"]),
            alpha_e=float(r_3c["Electron Spectral Index Best Fit"]),
            L_p=0.0, gamma_p_min=100.0, gamma_p_max=3.0e6, alpha_p=1.0,
        ),
        "B_psyn": 60.0, "gpmax_psyn": 4.0e8, "R_opaque_scale": 0.08,
    })
    # 2. FSRQ flaring (3C 279 x10 flare, compact R' = 0.5 R_Q, stronger Compton dominance)
    states.append({
        "state_id": "FSRQ_F_3C279", "class": "FSRQ", "activity": "flaring",
        "base": ls.BlazarParams(
            name="3C 279 flare", blazar_class="FSRQ", z=float(r_3c["Redshift"]),
            R_blob=0.5 * float(r_3c["Blob Radius Best Fit"]), B=float(r_3c["B-Field Best Fit"]),
            Gamma_b=float(r_3c["Bulk Lorentz Best Fit"]), delta_D=float(r_3c["Bulk Lorentz Best Fit"]),
            M_BH=float(r_3c["Black Hole Mass"]), L_disk=float(r_3c["Disk Luminosity"]),
            R_diss=0.95 * (1.0e17 * math.sqrt(float(r_3c["Disk Luminosity"]) / 1e45)),  # inside BLR!
            L_e=5.0 * float(r_3c["Electron Luminosity Best Fit"]),
            gamma_e_min=float(r_3c["Electron Min Lorentz Factor Best Fit"]),
            gamma_e_max=1.5 * float(r_3c["Electron Max Lorentz Factor Best Fit"]),
            alpha_e=2.2,
            L_p=0.0, gamma_p_min=100.0, gamma_p_max=3.0e6, alpha_p=1.0,
        ),
        "B_psyn": 80.0, "gpmax_psyn": 4.0e8, "R_opaque_scale": 0.10,
    })
    # 3. Compact high-B FSRQ (PKS 2345-16, top-5 Rodrigues neutrino blazar)
    states.append({
        "state_id": "FSRQ_Q_PKS2345", "class": "FSRQ", "activity": "quiescent",
        "base": ls.BlazarParams(
            name="PKS 2345-16", blazar_class="FSRQ", z=float(r_2345["Redshift"]),
            R_blob=float(r_2345["Blob Radius Best Fit"]), B=float(r_2345["B-Field Best Fit"]),
            Gamma_b=float(r_2345["Bulk Lorentz Best Fit"]), delta_D=float(r_2345["Bulk Lorentz Best Fit"]),
            M_BH=float(r_2345["Black Hole Mass"]), L_disk=float(r_2345["Disk Luminosity"]),
            R_diss=float(r_2345["Dissipation Radius Best Fit"]),
            L_e=float(r_2345["Electron Luminosity Best Fit"]),
            gamma_e_min=float(r_2345["Electron Min Lorentz Factor Best Fit"]),
            gamma_e_max=float(r_2345["Electron Max Lorentz Factor Best Fit"]),
            alpha_e=float(r_2345["Electron Spectral Index Best Fit"]),
            L_p=0.0, gamma_p_min=100.0, gamma_p_max=1.0e6, alpha_p=1.0,
        ),
        "B_psyn": 60.0, "gpmax_psyn": 4.0e8, "R_opaque_scale": 0.10,
    })
    # 4. LBL quiescent (PKS 0426-380, weak-field SSC-dominated top neutrino LBL)
    states.append({
        "state_id": "LBL_Q_PKS0426", "class": "LBL", "activity": "quiescent",
        "base": ls.BlazarParams(
            name="PKS 0426-380", blazar_class="LBL", z=float(r_0426["Redshift"]),
            R_blob=float(r_0426["Blob Radius Best Fit"]), B=float(r_0426["B-Field Best Fit"]),
            Gamma_b=float(r_0426["Bulk Lorentz Best Fit"]), delta_D=float(r_0426["Bulk Lorentz Best Fit"]),
            M_BH=float(r_0426["Black Hole Mass"]), L_disk=float(r_0426["Disk Luminosity"]),
            R_diss=0.0,
            L_e=float(r_0426["Electron Luminosity Best Fit"]),
            gamma_e_min=float(r_0426["Electron Min Lorentz Factor Best Fit"]),
            gamma_e_max=float(r_0426["Electron Max Lorentz Factor Best Fit"]),
            alpha_e=float(r_0426["Electron Spectral Index Best Fit"]),
            L_p=0.0, gamma_p_min=100.0, gamma_p_max=3.0e6, alpha_p=1.0,
        ),
        "B_psyn": 40.0, "gpmax_psyn": 6.0e8, "R_opaque_scale": 0.05,
    })
    # 5. LBL flaring (PKS 0426-380 x10 flare, compact R' = 0.5 R_Q)
    states.append({
        "state_id": "LBL_F_PKS0426", "class": "LBL", "activity": "flaring",
        "base": ls.BlazarParams(
            name="PKS 0426-380 flare", blazar_class="LBL", z=float(r_0426["Redshift"]),
            R_blob=0.5 * float(r_0426["Blob Radius Best Fit"]), B=float(r_0426["B-Field Best Fit"]),
            Gamma_b=float(r_0426["Bulk Lorentz Best Fit"]), delta_D=float(r_0426["Bulk Lorentz Best Fit"]),
            M_BH=float(r_0426["Black Hole Mass"]), L_disk=float(r_0426["Disk Luminosity"]),
            R_diss=0.0,
            L_e=3.0 * float(r_0426["Electron Luminosity Best Fit"]),
            gamma_e_min=float(r_0426["Electron Min Lorentz Factor Best Fit"]),
            gamma_e_max=1.5 * float(r_0426["Electron Max Lorentz Factor Best Fit"]),
            alpha_e=float(r_0426["Electron Spectral Index Best Fit"]),
            L_p=0.0, gamma_p_min=100.0, gamma_p_max=3.0e6, alpha_p=1.0,
        ),
        "B_psyn": 60.0, "gpmax_psyn": 6.0e8, "R_opaque_scale": 0.05,
    })
    # 6. HBL quiescent (Mkn 421, classic low-compactness TeV SSC)
    states.append({
        "state_id": "HBL_Q_Mkn421", "class": "HBL", "activity": "quiescent",
        "base": ls.BlazarParams(
            name="Mkn 421", blazar_class="HBL", z=float(r_421["Redshift"]),
            R_blob=float(r_421["Blob Radius Best Fit"]), B=float(r_421["B-Field Best Fit"]),
            Gamma_b=float(r_421["Bulk Lorentz Best Fit"]), delta_D=float(r_421["Bulk Lorentz Best Fit"]),
            M_BH=float(r_421["Black Hole Mass"]), L_disk=float(r_421["Disk Luminosity"]),
            R_diss=0.0,
            L_e=float(r_421["Electron Luminosity Best Fit"]),
            gamma_e_min=float(r_421["Electron Min Lorentz Factor Best Fit"]),
            gamma_e_max=float(r_421["Electron Max Lorentz Factor Best Fit"]),
            alpha_e=float(r_421["Electron Spectral Index Best Fit"]),
            L_p=0.0, gamma_p_min=100.0, gamma_p_max=1.0e7, alpha_p=1.0,
        ),
        "B_psyn": 30.0, "gpmax_psyn": 1.0e9, "R_opaque_scale": 0.03,
    })
    # 7. HBL flaring (Mkn 421 x10 flare, harder electron cutoff)
    states.append({
        "state_id": "HBL_F_Mkn421", "class": "HBL", "activity": "flaring",
        "base": ls.BlazarParams(
            name="Mkn 421 flare", blazar_class="HBL", z=float(r_421["Redshift"]),
            R_blob=0.5 * float(r_421["Blob Radius Best Fit"]), B=float(r_421["B-Field Best Fit"]),
            Gamma_b=float(r_421["Bulk Lorentz Best Fit"]), delta_D=float(r_421["Bulk Lorentz Best Fit"]),
            M_BH=float(r_421["Black Hole Mass"]), L_disk=float(r_421["Disk Luminosity"]),
            R_diss=0.0,
            L_e=3.5 * float(r_421["Electron Luminosity Best Fit"]),
            gamma_e_min=float(r_421["Electron Min Lorentz Factor Best Fit"]),
            gamma_e_max=2.5 * float(r_421["Electron Max Lorentz Factor Best Fit"]),
            alpha_e=1.65,
            L_p=0.0, gamma_p_min=100.0, gamma_p_max=1.0e7, alpha_p=1.0,
        ),
        "B_psyn": 50.0, "gpmax_psyn": 1.5e9, "R_opaque_scale": 0.03,
    })
    return states


def clone_params(p: ls.BlazarParams, **kw):
    d = dict(p.__dict__)
    d.update(kw)
    return ls.BlazarParams(**d)


def solve_fixed_FGeV(solver, base_p, F_target, L_p, Le_ref, fr_guess, Le_floor_frac=1e-4, solver_final=None):
    """
    Hold F_GeV (0.1-100 GeV) within ~5% of F_target by adjusting L_e using
    warm-start linear subtraction: Le_new = Le * (F_target - F_had) / F_lep.
    Uses `solver` for fast inner probes and `solver_final` (if supplied) for
    the final tightly-converged evaluation.
    """
    Le_lo = Le_ref * Le_floor_frac
    Le_cur = max(Le_lo, Le_ref * max(0.01, 1.0 - min(fr_guess, 0.99)))
    res = solver.solve(clone_params(base_p, L_p=L_p, L_e=Le_cur))
    for _ in range(2):
        m = res["metrics"]
        fm = m["F_GeV"]
        if fm > 0 and abs(fm - F_target) / F_target < 0.05:
            break
        f_had = m["f_had_GeV"] * fm
        f_lep = max((1.0 - m["f_had_GeV"]) * fm, 1e-99)
        if f_had >= F_target:
            # Hadronic already meets/exceeds target: drop to pure-hadronic floor
            if Le_cur > Le_lo * 1.1:
                Le_cur = Le_lo
                res = solver.solve(clone_params(base_p, L_p=L_p, L_e=Le_cur))
            break
        needed_lep = F_target - f_had
        fac = max(0.02, min(50.0, needed_lep / f_lep))
        Le_cur = max(Le_lo, min(Le_ref * 20.0, Le_cur * fac))
        res = solver.solve(clone_params(base_p, L_p=L_p, L_e=Le_cur))
    if solver_final is not None:
        res = solver_final.solve(clone_params(base_p, L_p=L_p, L_e=Le_cur))
    return res


def fit_proton_synch_point(sv_fast, sv_final, base, B_p, gp_p, anchor_m, F_target,
                           alpha_e_override=None, gemax_mult=1.0, target_mode="gmean_ox"):
    """
    Fit a proton-synchrotron solution at magnetic field B_p while rescaling
    primary-electron Lorentz factors as sqrt(B_0 / B_p) (preserving the
    synchrotron peak frequency nu_c ~ B * gamma_e^2) and simultaneously
    matching both the 0.1-100 GeV anchor flux and the low-energy (optical/X-ray)
    anchor spectrum before running a final converged solve.
    """
    sc = math.sqrt(base.B / B_p)
    ge_min_s = max(1.5, base.gamma_e_min * sc)
    ge_max_s = max(ge_min_s * 10.0, base.gamma_e_max * sc * gemax_mult)
    ae = base.alpha_e if alpha_e_override is None else alpha_e_override
    Le_cur = base.L_e * (0.25 if base.blazar_class == "HBL" else 0.03)
    Lp_cur = base.L_e * (2.0 if base.blazar_class == "HBL" else 20.0 * (60.0 / max(B_p, 1.0)))
    for _ in range(5):
        p_cur = clone_params(
            base, B=B_p, gamma_e_min=ge_min_s, gamma_e_max=ge_max_s,
            alpha_e=ae, gamma_p_max=gp_p, L_e=Le_cur, L_p=Lp_cur,
        )
        rp = sv_fast.solve(p_cur)
        m = rp["metrics"]
        if (not np.isfinite(m["F_GeV"])) or m["F_GeV"] <= 0:
            break
        rOpt = m["F_opt"] / max(anchor_m["F_opt"], 1e-99)
        rX = m["F_X"] / max(anchor_m["F_X"], 1e-99)
        rGeV = m["F_GeV"] / max(F_target, 1e-99)
        err_e = math.sqrt(max(rOpt, 1e-30) * max(rX, 1e-30)) if target_mode == "gmean_ox" else rOpt
        if abs(rGeV - 1.0) < 0.03 and abs(err_e - 1.0) < 0.05:
            break
        Lp_cur *= (F_target / max(m["F_GeV"], 1e-99)) ** 0.85
        if err_e > 0:
            Le_cur *= (1.0 / err_e) ** 0.85
        Le_cur = max(base.L_e * 1e-6, min(base.L_e * 50.0, Le_cur))
        Lp_cur = max(base.L_e * 1e-4, min(base.L_e * 1e5, Lp_cur))
    p_fin = clone_params(
        base, B=B_p, gamma_e_min=ge_min_s, gamma_e_max=ge_max_s,
        alpha_e=ae, gamma_p_max=gp_p, L_e=Le_cur, L_p=Lp_cur,
    )
    return sv_final.solve(p_fin)


def extract_row(state_id, cls, activity, regime, res, anchor_m, F_target):
    m = res["metrics"]
    p = res["params"]
    # Exact calorimetric diagnostic quantities:
    L_EM_had = (m["L_p_cool_pg"] - m["L_nu_esc"]) + m["L_p_cool_bh"] + m["L_p_cool_syn"]
    R_EM_nu = L_EM_had / max(m["L_nu_esc"], 1e-99) if m["L_nu_esc"] > 0 else np.nan
    # Fraction of L_EM_had escaping in GeV and in (X + MeV) bands (comoving equiv)
    obs_pref = (p["delta_D"] ** 4) / (4.0 * math.pi * mp.luminosity_distance_cm(p["z"]) ** 2)
    L_GeV_had_com = (m["f_had_GeV"] * m["F_GeV"]) / obs_pref if obs_pref > 0 else 0.0
    L_XMeV_had_com = (m["f_had_X"] * m["F_X"] + m["f_had_MeV"] * m["F_MeV"]) / obs_pref if obs_pref > 0 else 0.0
    zeta_GeV = L_GeV_had_com / max(L_EM_had, 1e-99) if L_EM_had > 0 else np.nan
    zeta_XMeV = L_XMeV_had_com / max(L_EM_had, 1e-99) if L_EM_had > 0 else np.nan
    # Analytic calorimetric X+MeV bound on L_nu / L_GeV (only meaningful when had > 0 & zeta_XMeV > 0)
    bound_Lnu_LGeV = ((m["F_X"] + m["F_MeV"]) / m["F_GeV"]) / (zeta_XMeV * R_EM_nu) if (
        m["L_nu_esc"] > 0 and zeta_XMeV and zeta_XMeV > 1e-6 and R_EM_nu and R_EM_nu > 0
    ) else np.nan
    # SED consistency ratios relative to fixed leptonic anchor state
    rat_X = m["F_X"] / max(anchor_m["F_X"], 1e-99)
    rat_MeV = m["F_MeV"] / max(anchor_m["F_MeV"], 1e-99)
    rat_GeV = m["F_GeV"] / max(F_target, 1e-99)
    rat_TeV = m["F_TeV"] / max(anchor_m["F_TeV"], 1e-99)
    rat_opt = m["F_opt"] / max(anchor_m["F_opt"], 1e-99)
    # Two-sided SED consistency criterion: GeV within +-25%, optical and X-ray
    # both within a factor of 3 above AND below the anchor (1/3 <= rat <= 3),
    # and TeV not overshot >10x. Also track stricter lower-TeV (>=0.1), converged,
    # and 5-band (including 1/3 <= rat_MeV <= 3) flags explicitly.
    sed_allowed_2s = (
        (abs(rat_GeV - 1.0) <= 0.25)
        and (1.0 / 3.0 <= rat_X <= 3.0)
        and (1.0 / 3.0 <= rat_opt <= 3.0)
        and (rat_TeV <= 10.0)
    )
    sed_allowed_2s_tev = sed_allowed_2s and (rat_TeV >= 0.1)
    sed_allowed_2s_conv = sed_allowed_2s and bool(res["converged"])
    sed_allowed_all5 = sed_allowed_2s_tev and (1.0 / 3.0 <= rat_MeV <= 3.0)
    return {
        "state_id": state_id, "class": cls, "activity": activity, "regime": regime,
        "B_G": p["B"], "R_blob_cm": p["R_blob"], "Gamma_b": p["Gamma_b"],
        "gamma_e_min": p["gamma_e_min"], "gamma_e_max": p["gamma_e_max"], "alpha_e": p["alpha_e"],
        "gamma_p_max": p["gamma_p_max"], "L_e": p["L_e"], "L_p": p["L_p"],
        "baryonic_loading": m["baryonic_loading"],
        "converged": res["converged"], "n_iter": res["n_iter"], "rel_diff": res["rel_diff"], "e_res_glob": m["e_res_glob"],
        "F_opt": m["F_opt"], "F_X": m["F_X"], "F_MeV": m["F_MeV"], "F_GeV": m["F_GeV"], "F_TeV": m["F_TeV"],
        "F_nu_all": m["F_nu_all"], "F_nu_mu": m["F_nu_mu"], "E_nu_pk_PeV": m["E_nu_pk_PeV"],
        "f_had_GeV": m["f_had_GeV"], "f_had_gam_all": m["f_had_gam_all"],
        "f_had_X": m["f_had_X"], "f_had_MeV": m["f_had_MeV"],
        "L_nu_over_L_GeV": m["L_nu_over_L_GeV"], "L_numu_over_L_GeV": m["L_numu_over_L_GeV"],
        "L_CR_over_L_GeV": m["L_CR_over_L_GeV"], "L_CR_gt1PeV_over_L_GeV": m["L_CR_gt1PeV_over_L_GeV"],
        "L_X_over_L_GeV": m["L_X_over_L_GeV"], "L_MeV_over_L_GeV": m["L_MeV_over_L_GeV"],
        "tau_gg_1GeV": m["tau_gg_1GeV"], "tau_gg_10GeV": m["tau_gg_10GeV"],
        "tau_gg_100GeV": m["tau_gg_100GeV"], "tau_gg_1TeV": m["tau_gg_1TeV"],
        "ell_gam": m["ell_gam"], "ell_inj": m["ell_inj"],
        "P_jet_2s": m["P_jet_2s"], "L_Edd": m["L_Edd"], "P_jet_over_LEdd": m["P_jet_over_LEdd"],
        "nu_eff_pg": m["nu_eff_pg"], "bh_eff": m["bh_eff"], "pg_eff": m["pg_eff"],
        "psyn_eff": m["psyn_eff"], "cr_esc_eff": m["cr_esc_eff"],
        "R_EM_nu": R_EM_nu, "zeta_GeV": zeta_GeV, "zeta_XMeV": zeta_XMeV,
        "calor_bound_Lnu_LGeV": bound_Lnu_LGeV,
        "rat_X": rat_X, "rat_MeV": rat_MeV, "rat_GeV": rat_GeV, "rat_TeV": rat_TeV, "rat_opt": rat_opt,
        "sed_allowed_3x": bool(sed_allowed_2s),
        "sed_allowed_2s": bool(sed_allowed_2s),
        "sed_allowed_2s_tev": bool(sed_allowed_2s_tev),
        "sed_allowed_2s_conv": bool(sed_allowed_2s_conv),
        "sed_allowed_all5": bool(sed_allowed_all5),
    }


def add_two_sided_flags(df):
    """Apply consistent symmetric two-sided SED flags across every row."""
    ok2s = (
        (df["rat_GeV"].sub(1.0).abs() <= 0.25)
        & (df["rat_X"] >= 1.0 / 3.0) & (df["rat_X"] <= 3.0)
        & (df["rat_opt"] >= 1.0 / 3.0) & (df["rat_opt"] <= 3.0)
        & (df["rat_TeV"] <= 10.0)
    )
    df["sed_allowed_3x"] = ok2s.astype(bool)
    df["sed_allowed_2s"] = ok2s.astype(bool)
    df["sed_allowed_2s_tev"] = (ok2s & (df["rat_TeV"] >= 0.1)).astype(bool)
    df["sed_allowed_2s_conv"] = (ok2s & df["converged"].astype(bool)).astype(bool)
    df["sed_allowed_all5"] = (df["sed_allowed_2s_tev"] & (df["rat_MeV"] >= 1.0 / 3.0) & (df["rat_MeV"] <= 3.0)).astype(bool)
    return df


def main():
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument("--part", type=int, default=-1, help="-1=all, 0=states[0:3], 1=states[3:]")
    ap.add_argument("--merge", action="store_true", help="merge part0 and part1 outputs")
    ap.add_argument("--patch-3c279", action="store_true", help="recompute only updated FSRQ_Q_3C279 A/B rows into sweep_part0.csv")
    args = ap.parse_args()

    if args.merge:
        df0 = pd.read_csv(os.path.join(HERE, "sweep_part0.csv"))
        df1 = pd.read_csv(os.path.join(HERE, "sweep_part1.csv"))
        df_raw = add_two_sided_flags(pd.concat([df0, df1], ignore_index=True))
        df_raw.to_csv(os.path.join(HERE, "sweep_results_raw.csv"), index=False)
        # Keep only numerically clean, finite, sub-runaway points in primary sweep_results.csv
        good_mask = (
            np.isfinite(df_raw["F_GeV"])
            & np.isfinite(df_raw["F_nu_all"])
            & np.isfinite(df_raw["e_res_glob"])
            & (df_raw["e_res_glob"].abs() < 0.05)
            & (df_raw["tau_gg_10GeV"] < 100.0)
            & (df_raw["rat_GeV"] > 0.02)
            & (df_raw["rat_GeV"] < 20.0)
        )
        df_out = df_raw[good_mask].copy()
        df_out.to_csv(os.path.join(HERE, "sweep_results.csv"), index=False)
        print(f"Filtered {len(df_raw) - len(df_out)} runaway/overflowed rows -> kept {len(df_out)} clean rows.")
        s0 = np.load(os.path.join(HERE, "sweep_seds_part0.npz"))
        s1 = np.load(os.path.join(HERE, "sweep_seds_part1.npz"))
        merged = {k: s0[k] for k in s0.files}
        merged.update({k: s1[k] for k in s1.files})
        np.savez_compressed(os.path.join(HERE, "sweep_representative_seds.npz"), **merged)
        summary = []
        for (sid, reg), g in df_out.groupby(["state_id", "regime"]):
            g_ok = g[g["sed_allowed_2s"]]
            g_okc = g[g["sed_allowed_2s_conv"]]
            g_pure = g.sort_values("f_had_GeV").iloc[-1]
            g_mid = g.iloc[(g["f_had_GeV"] - 0.5).abs().argmin()]
            summary.append({
                "state_id": sid, "regime": reg, "n_pts": int(len(g)),
                "n_converged": int(g["converged"].sum()),
                "max_f_had_allowed_3x": float(g_ok["f_had_GeV"].max()) if len(g_ok) else 0.0,
                "max_Lnu_LGeV_allowed_3x": float(g_ok["L_nu_over_L_GeV"].max()) if len(g_ok) else 0.0,
                "max_LCR_LGeV_allowed_3x": float(g_ok["L_CR_over_L_GeV"].max()) if len(g_ok) else 0.0,
                "max_f_had_allowed_2s_conv": float(g_okc["f_had_GeV"].max()) if len(g_okc) else 0.0,
                "max_Lnu_LGeV_allowed_2s_conv": float(g_okc["L_nu_over_L_GeV"].max()) if len(g_okc) else 0.0,
                "min_Lnu_LGeV_allowed_2s_conv": float(g_okc[g_okc["f_had_GeV"] > 0]["L_nu_over_L_GeV"].min()) if len(g_okc[g_okc["f_had_GeV"] > 0]) else 0.0,
                "max_LCR_LGeV_allowed_2s_conv": float(g_okc["L_CR_over_L_GeV"].max()) if len(g_okc) else 0.0,
                "f50_Lnu_LGeV": float(g_mid["L_nu_over_L_GeV"]),
                "f50_LCR_LGeV": float(g_mid["L_CR_over_L_GeV"]),
                "f50_LX_LGeV": float(g_mid["L_X_over_L_GeV"]),
                "f50_R_EM_nu": float(g_mid["R_EM_nu"]) if pd.notna(g_mid["R_EM_nu"]) else None,
                "pure_f_had": float(g_pure["f_had_GeV"]),
                "pure_Lnu_LGeV": float(g_pure["L_nu_over_L_GeV"]),
                "pure_LCR_LGeV": float(g_pure["L_CR_over_L_GeV"]),
                "pure_Pj_LEdd": float(g_pure["P_jet_over_LEdd"]),
                "pure_tau10GeV": float(g_pure["tau_gg_10GeV"]),
                "pure_tau1TeV": float(g_pure["tau_gg_1TeV"]),
                "max_e_res_glob": float(g["e_res_glob"].abs().max()),
            })
        with open(os.path.join(HERE, "sweep_summary.json"), "w") as f:
            json.dump(summary, f, indent=2)
        print("Merged sweep_results.csv:", len(df_out), "rows")
        print(pd.DataFrame(summary)[["state_id", "regime", "max_f_had_allowed_3x", "max_Lnu_LGeV_allowed_3x", "pure_Lnu_LGeV", "pure_LCR_LGeV", "pure_Pj_LEdd", "pure_tau10GeV"]].to_string(index=False))
        return

    csv_path = os.path.join(HERE, "data", "model_parameters.csv")
    if not os.path.exists(csv_path):
        csv_path = os.path.join(ROOT, ".tmp/xrod_model_parameters.csv")
    df = pd.read_csv(csv_path)
    states = build_states(df)
    if args.patch_3c279:
        st = states[0]  # FSRQ_Q_3C279
        sid, cls, act, base = st["state_id"], st["class"], st["activity"], st["base"]
        sv_fast = ls.LepHadSolver(ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=25, tol=5e-4, damping=0.55))
        sv_std = ls.LepHadSolver(ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=50, tol=5e-5, damping=0.55))
        sv_hi = ls.LepHadSolver(ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=100, tol=5e-5, damping=0.45))
        df0_old = pd.read_csv(os.path.join(HERE, "sweep_part0.csv"))
        s0_old = dict(np.load(os.path.join(HERE, "sweep_seds_part0.npz")))
        res0 = sv_hi.solve(base)
        anchor_m = res0["metrics"]
        F_target = anchor_m["F_GeV"]
        new_rows = [extract_row(sid, cls, act, "A_hybrid_pgBH", res0, anchor_m, F_target)]
        s0_old[f"{sid}_E"] = res0["E_obs_eV"]
        s0_old[f"{sid}_lep_tot"] = res0["nuFnu_tot"]
        probe_lp = base.L_e * 1e4
        rp_p = sv_std.solve(clone_params(base, L_p=probe_lp, L_e=base.L_e * 1e-3))
        lp_full = probe_lp * (F_target / max(rp_p["metrics"]["F_GeV"], 1e-99))
        saved_mid = False
        for fr in [0.01, 0.05, 0.20, 0.55, 1.00]:
            lp = lp_full * fr
            if fr >= 1.00:
                res = sv_fast.solve(clone_params(base, L_p=lp, L_e=base.L_e * 1e-4))
                if res["metrics"]["F_GeV"] > 0 and abs(res["metrics"]["F_GeV"] - F_target) / F_target > 0.08:
                    lp = lp * (F_target / res["metrics"]["F_GeV"])
                res = sv_hi.solve(clone_params(base, L_p=lp, L_e=base.L_e * 1e-4))
            else:
                res = solve_fixed_FGeV(sv_fast, base, F_target, lp, base.L_e, fr, Le_floor_frac=1e-4, solver_final=sv_hi)
            row = extract_row(sid, cls, act, "A_hybrid_pgBH", res, anchor_m, F_target)
            new_rows.append(row)
            if (not saved_mid) and row["f_had_GeV"] >= 0.18:
                s0_old[f"{sid}_A_hybrid_pgBH_tot"] = res["nuFnu_tot"]
                s0_old[f"{sid}_A_hybrid_pgBH_lep"] = res["nuFnu_lep"]
                s0_old[f"{sid}_A_hybrid_pgBH_had"] = res["nuFnu_had"]
                s0_old[f"{sid}_A_hybrid_pgBH_nu"] = res["nuFnu_nu_all"]
                s0_old[f"{sid}_A_hybrid_pgBH_tau"] = res["tau_gg"]
                saved_mid = True
            print(f"  [patch] 3C279 A fr={fr:4.2f} conv={row['converged']} f_had={row['f_had_GeV']:.3f} rOpt={row['rat_opt']:.2f} rX={row['rat_X']:.2f} rG={row['rat_GeV']:.2f} rT={row['rat_TeV']:.2f} Lnu/LG={row['L_nu_over_L_GeV']:.4f} ok2s={row['sed_allowed_2s']}", flush=True)
        for B_p in [60.0, 80.0, 100.0]:
            gp_p = st["gpmax_psyn"] * math.sqrt(st["B_psyn"] / B_p)
            rp = fit_proton_synch_point(
                sv_fast, sv_hi, base, B_p, gp_p, anchor_m, F_target,
                alpha_e_override=1.5, gemax_mult=2.0, target_mode="gmean_ox",
            )
            row = extract_row(sid, cls, act, "B_proton_synch", rp, anchor_m, F_target)
            new_rows.append(row)
            if abs(B_p - 80.0) < 0.1:
                s0_old[f"{sid}_B_proton_synch_tot"] = rp["nuFnu_tot"]
                s0_old[f"{sid}_B_proton_synch_lep"] = rp["nuFnu_lep"]
                s0_old[f"{sid}_B_proton_synch_had"] = rp["nuFnu_had"]
                s0_old[f"{sid}_B_proton_synch_nu"] = rp["nuFnu_nu_all"]
                s0_old[f"{sid}_B_proton_synch_tau"] = rp["tau_gg"]
            print(f"  [patch] 3C279 B={B_p:5.1f} conv={row['converged']} f_had={row['f_had_GeV']:.3f} rOpt={row['rat_opt']:.2f} rX={row['rat_X']:.2f} rG={row['rat_GeV']:.2f} rT={row['rat_TeV']:.2f} Lnu/LG={row['L_nu_over_L_GeV']:.4f} ok2s={row['sed_allowed_2s']}", flush=True)
        keep = ~((df0_old["state_id"] == "FSRQ_Q_3C279") & (df0_old["regime"].isin(["A_hybrid_pgBH", "B_proton_synch"])))
        df_new = pd.concat([pd.DataFrame(new_rows), df0_old[keep]], ignore_index=True)
        df_new = add_two_sided_flags(df_new)
        df_new.to_csv(os.path.join(HERE, "sweep_part0.csv"), index=False)
        np.savez_compressed(os.path.join(HERE, "sweep_seds_part0.npz"), **s0_old)
        print(f"Patched sweep_part0.csv ({len(df_new)} rows)", flush=True)
        return

    if args.part == 0:
        states = states[:3]
    elif args.part == 1:
        states = states[3:]
    cfg_fast = ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=25, tol=5e-4, damping=0.55)
    cfg_std = ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=50, tol=5e-5, damping=0.55)
    cfg_hi = ls.SolverConfig(n_dec_e=12, n_dec_p=12, n_dec_ph=12, max_iter=100, tol=5e-5, damping=0.45)
    sv_fast = ls.LepHadSolver(cfg_fast)
    sv_std = ls.LepHadSolver(cfg_std)
    sv_hi = ls.LepHadSolver(cfg_hi)

    all_rows = []
    saved_seds = {}

    for st in states:
        sid, cls, act, base = st["state_id"], st["class"], st["activity"], st["base"]
        solver = sv_hi if sid == "FSRQ_Q_3C279" else sv_std
        print(f"\n=== State {sid} ({cls}, {act}) ===", flush=True)
        t_st = time.time()
        res0 = solver.solve(base)
        anchor_m = res0["metrics"]
        F_target = anchor_m["F_GeV"]
        print(f"  Anchor pure-lep: conv={res0['converged']} it={res0['n_iter']} F_GeV={F_target:.2e}, F_X={anchor_m['F_X']:.2e}, F_MeV={anchor_m['F_MeV']:.2e}, tau10={anchor_m['tau_gg_10GeV']:.2e}, Pj/Ledd={anchor_m['P_jet_over_LEdd']:.3g}", flush=True)
        all_rows.append(extract_row(sid, cls, act, "A_hybrid_pgBH", res0, anchor_m, F_target))
        if sid in ("FSRQ_Q_3C279", "FSRQ_Q_PKS2345", "LBL_Q_PKS0426", "HBL_Q_Mkn421", "HBL_F_Mkn421"):
            saved_seds[f"{sid}_E"] = res0["E_obs_eV"]
            saved_seds[f"{sid}_lep_tot"] = res0["nuFnu_tot"]

        def run_regime(regime, reg_base):
            reg_sv = sv_std if regime == "C_opaque_core" else solver
            Le_ref = base.L_e
            if regime != "A_hybrid_pgBH":
                r_l = sv_std.solve(clone_params(reg_base, L_p=0.0))
                if r_l["metrics"]["F_GeV"] > 0:
                    Le_ref = base.L_e * math.sqrt(F_target / r_l["metrics"]["F_GeV"])
            probe_lp = base.L_e * (1e3 if regime == "C_opaque_core" else 1e4)
            rp = sv_std.solve(clone_params(reg_base, L_p=probe_lp, L_e=base.L_e * 1e-3))
            fg_p = rp["metrics"]["F_GeV"]
            lp_full = probe_lp * (F_target / max(fg_p, 1e-99))
            if regime == "C_opaque_core":
                rp2 = sv_std.solve(clone_params(reg_base, L_p=lp_full, L_e=base.L_e * 1e-3))
                if rp2["metrics"]["F_GeV"] > 0:
                    lp_full *= (F_target / rp2["metrics"]["F_GeV"]) ** 0.85
            fracs = [0.01, 0.05, 0.20, 0.55, 1.00]
            saved_mid = False
            for fr in fracs:
                lp = lp_full * fr
                if fr >= 1.00:
                    res = sv_fast.solve(clone_params(reg_base, L_p=lp, L_e=base.L_e * 1e-4))
                    if res["metrics"]["F_GeV"] > 0 and abs(res["metrics"]["F_GeV"] - F_target) / F_target > 0.08:
                        lp = lp * (F_target / res["metrics"]["F_GeV"])
                    res = reg_sv.solve(clone_params(reg_base, L_p=lp, L_e=base.L_e * 1e-4))
                else:
                    res = solve_fixed_FGeV(sv_fast, reg_base, F_target, lp, Le_ref, fr, Le_floor_frac=1e-4, solver_final=reg_sv)
                row = extract_row(sid, cls, act, regime, res, anchor_m, F_target)
                all_rows.append(row)
                if (not saved_mid) and row["f_had_GeV"] >= 0.18 and sid in ("FSRQ_Q_3C279", "LBL_Q_PKS0426", "HBL_Q_Mkn421", "HBL_F_Mkn421"):
                    saved_seds[f"{sid}_{regime}_tot"] = res["nuFnu_tot"]
                    saved_seds[f"{sid}_{regime}_lep"] = res["nuFnu_lep"]
                    saved_seds[f"{sid}_{regime}_had"] = res["nuFnu_had"]
                    saved_seds[f"{sid}_{regime}_nu"] = res["nuFnu_nu_all"]
                    saved_seds[f"{sid}_{regime}_tau"] = res["tau_gg"]
                    saved_mid = True
                print(f"    {regime:15s} fr={fr:4.2f} conv={str(row['converged']):5s} f_had={row['f_had_GeV']:.3f} rOpt={row['rat_opt']:.2f} rX={row['rat_X']:.2f} rG={row['rat_GeV']:.2f} rT={row['rat_TeV']:.2f} Lnu/LG={row['L_nu_over_L_GeV']:.3e} LCR/LG={row['L_CR_over_L_GeV']:.2e} ok2s={row['sed_allowed_2s']}", flush=True)

        run_regime("A_hybrid_pgBH", base)

        # Regime B: Proton-synchrotron.
        # For quiescent 3C 279, high-B EC X-ray suppression requires refitting the
        # fast-cooled primary-electron synchrotron slope (alpha_e=1.5, gemax_mult=2.0)
        # across B = 60, 80, 100 G to pass the same two-sided spectral test as hybrid;
        # fixed-alpha_e=2.75 diagnostics are recorded in verify_psyn_refit.csv.
        if sid == "FSRQ_Q_3C279":
            for B_p in [60.0, 80.0, 100.0]:
                gp_p = st["gpmax_psyn"] * math.sqrt(st["B_psyn"] / B_p)
                rp = fit_proton_synch_point(
                    sv_fast, solver, base, B_p, gp_p, anchor_m, F_target,
                    alpha_e_override=1.5, gemax_mult=2.0, target_mode="gmean_ox",
                )
                row = extract_row(sid, cls, act, "B_proton_synch", rp, anchor_m, F_target)
                all_rows.append(row)
                if abs(B_p - 80.0) < 0.1:
                    saved_seds[f"{sid}_B_proton_synch_tot"] = rp["nuFnu_tot"]
                    saved_seds[f"{sid}_B_proton_synch_lep"] = rp["nuFnu_lep"]
                    saved_seds[f"{sid}_B_proton_synch_had"] = rp["nuFnu_had"]
                    saved_seds[f"{sid}_B_proton_synch_nu"] = rp["nuFnu_nu_all"]
                    saved_seds[f"{sid}_B_proton_synch_tau"] = rp["tau_gg"]
                print(f"    B_proton_synch  B={B_p:5.1f} conv={str(row['converged']):5s} f_had={row['f_had_GeV']:.3f} rOpt={row['rat_opt']:.2f} rX={row['rat_X']:.2f} rG={row['rat_GeV']:.2f} rT={row['rat_TeV']:.2f} Lnu/LG={row['L_nu_over_L_GeV']:.3e} LCR/LG={row['L_CR_over_L_GeV']:.2e} ok2s={row['sed_allowed_2s']}", flush=True)
        else:
            F_opt_tgt = anchor_m["F_opt"]
            for B_p in [30.0, st["B_psyn"], 100.0]:
                gp_p = st["gpmax_psyn"] * math.sqrt(st["B_psyn"] / B_p)
                p_ps = clone_params(base, B=B_p, gamma_p_max=gp_p, L_p=base.L_e * 50.0, L_e=base.L_e * 0.05)
                rp = sv_std.solve(p_ps)
                Le_cur = p_ps.L_e * (F_opt_tgt / max(rp["metrics"]["F_opt"], 1e-99)) if rp["metrics"]["F_opt"] > 0 else p_ps.L_e
                Lp_cur = p_ps.L_p * (F_target / max(rp["metrics"]["F_GeV"], 1e-99)) if rp["metrics"]["F_GeV"] > 0 else p_ps.L_p
                for _ in range(2):
                    p_cur = clone_params(base, B=B_p, gamma_p_max=gp_p, L_e=Le_cur, L_p=Lp_cur)
                    rp = sv_std.solve(p_cur)
                    if rp["metrics"]["F_GeV"] > 0 and abs(rp["metrics"]["F_GeV"] - F_target) / F_target > 0.08:
                        Lp_cur *= (F_target / rp["metrics"]["F_GeV"]) ** 0.9
                    if rp["metrics"]["F_opt"] > 0 and abs(rp["metrics"]["F_opt"] - F_opt_tgt) / max(F_opt_tgt, 1e-99) > 0.15:
                        Le_cur *= (F_opt_tgt / rp["metrics"]["F_opt"]) ** 0.9
                    if rp["metrics"]["F_GeV"] > 0 and abs(rp["metrics"]["F_GeV"] - F_target) / F_target <= 0.08:
                        break
                rp = sv_std.solve(clone_params(base, B=B_p, gamma_p_max=gp_p, L_e=Le_cur, L_p=Lp_cur))
                row = extract_row(sid, cls, act, "B_proton_synch", rp, anchor_m, F_target)
                all_rows.append(row)
                print(f"    B_proton_synch  B={B_p:5.1f} conv={str(row['converged']):5s} f_had={row['f_had_GeV']:.3f} rOpt={row['rat_opt']:.2f} rX={row['rat_X']:.2f} rG={row['rat_GeV']:.2f} rT={row['rat_TeV']:.2f} Lnu/LG={row['L_nu_over_L_GeV']:.3e} LCR/LG={row['L_CR_over_L_GeV']:.2e} ok2s={row['sed_allowed_2s']}", flush=True)

        p_opq = clone_params(base, R_blob=base.R_blob * st["R_opaque_scale"], gamma_p_max=base.gamma_p_max)
        run_regime("C_opaque_core", p_opq)
        print(f"  Done {sid} in {time.time()-t_st:.1f}s", flush=True)

    df_out = pd.DataFrame(all_rows)
    if args.part in (0, 1):
        df_out.to_csv(os.path.join(HERE, f"sweep_part{args.part}.csv"), index=False)
        np.savez_compressed(os.path.join(HERE, f"sweep_seds_part{args.part}.npz"), **saved_seds)
        print(f"Saved part {args.part}: {len(df_out)} rows", flush=True)
        return
    df_out.to_csv(os.path.join(HERE, "sweep_results.csv"), index=False)
    np.savez_compressed(os.path.join(HERE, "sweep_representative_seds.npz"), **saved_seds)

    # Compact summary table across states x regimes
    summary = []
    for (sid, reg), g in df_out.groupby(["state_id", "regime"]):
        g_had = g[g["f_had_GeV"] >= 0.05]
        g_ok = g[g["sed_allowed_3x"]]
        g_pure = g.sort_values("f_had_GeV").iloc[-1]
        g_mid = g.iloc[(g["f_had_GeV"] - 0.5).abs().argmin()] if len(g) else g_pure
        summary.append({
            "state_id": sid, "regime": reg,
            "n_pts": len(g),
            "max_f_had_allowed_3x": float(g_ok["f_had_GeV"].max()) if len(g_ok) else 0.0,
            "max_Lnu_LGeV_allowed_3x": float(g_ok["L_nu_over_L_GeV"].max()) if len(g_ok) else 0.0,
            "max_LCR_LGeV_allowed_3x": float(g_ok["L_CR_over_L_GeV"].max()) if len(g_ok) else 0.0,
            "f50_Lnu_LGeV": float(g_mid["L_nu_over_L_GeV"]),
            "f50_LCR_LGeV": float(g_mid["L_CR_over_L_GeV"]),
            "f50_LX_LGeV": float(g_mid["L_X_over_L_GeV"]),
            "f50_R_EM_nu": float(g_mid["R_EM_nu"]) if pd.notna(g_mid["R_EM_nu"]) else None,
            "pure_f_had": float(g_pure["f_had_GeV"]),
            "pure_Lnu_LGeV": float(g_pure["L_nu_over_L_GeV"]),
            "pure_LCR_LGeV": float(g_pure["L_CR_over_L_GeV"]),
            "pure_Pj_LEdd": float(g_pure["P_jet_over_LEdd"]),
            "pure_tau10GeV": float(g_pure["tau_gg_10GeV"]),
            "pure_tau1TeV": float(g_pure["tau_gg_1TeV"]),
            "max_e_res_glob": float(g["e_res_glob"].abs().max()),
        })
    with open(os.path.join(HERE, "sweep_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print("\n=== SUMMARY SAVED ===")
    print(pd.DataFrame(summary)[["state_id", "regime", "max_f_had_allowed_3x", "max_Lnu_LGeV_allowed_3x", "pure_Lnu_LGeV", "pure_LCR_LGeV", "pure_Pj_LEdd", "pure_tau10GeV"]].to_string(index=False))


if __name__ == "__main__":
    main()
