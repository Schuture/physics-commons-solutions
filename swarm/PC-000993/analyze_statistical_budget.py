#!/usr/bin/env python3
"""
Part B2: Multi-Encounter Statistical Radial Energy Budget (11-215 R_sun) &
Step-by-Step Causal Decomposition of the Dakeyo et al. (2026) +56% Energy Imbalance.

Uses ONLY the exact deterministic fixed day lists in download_cdfs.py (PSP_DAYS: 60 days
across 2020-2024 with sub-second 4 Sa/cyc MAG, live SQTN Te, and live SPAN-i alphas;
SOLO_DAYS: 76 evenly-spaced days across 2021-2024) + 6-year COHO1HR (2020-2025).

Explicitly compares:
  - Stage 0  : Dakeyo unweighted plug-in (gamma_e=5/3, no q_e)
  - Stage 0b : Window-mean Dakeyo (removes bin Jensen bias)
  - Stage 1  : + Exact point-by-point nonlinear K_R + S_R (Walen test)
  - Stage 2  : + Exact CGL anisotropic proton enthalpy (q_e = 0)
  - Stage 2a : + Live alpha particles (p + alpha + e per amu, q_e = 0)
  - Stage 3m : + Empirical measured PSP q_e (Halekas+23 Fig. 2, flat & r^-2.5 cos(theta_BR) decay)
  - Stage 3t : + Thermodynamic Q_e^ext = 0 closure assumption (upper bound, gamma_e=1.28)
  - Stage 4  : + Favre mass-flux weighting (no q_e, measured q_e, and Q_e^ext = 0)

Also computes PSP-only live-SQTN (all years and Dakeyo+26 Sec. 4.2 E4-E13 2020-2022 subset),
SIR/wind-family stratification, convergence tables, and 6-year COHO1HR sampling audit.

Run:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 analyze_statistical_budget.py
"""
import json
import os

import numpy as np
import pandas as pd

from cdf_loader import (
    COHO_ROOT, EV, GMSUN, M_PE, RSUN, RS_PER_AU,
    compute_multispecies_alpha_budget, compute_window_budget,
    empirical_halekas_qe_eV, load_ephemeris, load_psp_day, load_solo_day,
)
from download_cdfs import PSP_DAYS, PSP_STAT_DAYS, SOLO_DAYS, SOLO_STAT_DAYS

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def adaptive_tau_sec(r_Rs, scale=1.0):
    """Dakeyo+26 Eq. (1): f_inj = 1e-4 * (r / 1au)^(-1) => tau_inj = 1e4 * (r / 215.032) s."""
    return scale * 1.0e4 * (r_Rs / RS_PER_AU)


def segment_day_windows(d, Te_fit, tau_scale=1.0, fixed_tau_sec=None, gamma_e=1.28,
                        use_dakeyo_tzz=False, compute_alphas=True, solo_ahe_default=0.032):
    t = d["t"]
    if len(t) < 25:
        return []
    r_med = float(np.median(d["r_Rs"]))
    tau = float(fixed_tau_sec) if fixed_tau_sec is not None else max(300.0, adaptive_tau_sec(r_med, scale=tau_scale))

    p = Te_fit["Te_rv_fit"]
    Te_pred = p["A_eV_at_1Rs_300kms"] * (d["r_Rs"]**p["alpha_r"]) * ((d["V_kms"][:, 0] / 300.0)**p["beta_v"])
    has_live_Te = np.isfinite(d["Te_eV"]) & (d["Te_eV"] > 1.0) & (d["Te_eV"] < 300.0)
    Te_arr = np.where(has_live_Te, d["Te_eV"], Te_pred)

    t0 = t[0]
    w_ids = np.floor((t - t0) / tau).astype(int)
    rows = []
    for wid in np.unique(w_ids):
        m = w_ids == wid
        if m.sum() < 12 or (t[m][-1] - t[m][0]) < 0.3 * tau:
            continue
        b = compute_window_budget(
            d["n_cm3"][m], d["V_kms"][m], d["B_nT"][m],
            d["Tp_eV"][m], d["Tpar_eV"][m], d["Tperp_eV"][m],
            Te_arr[m], d["r_Rs"][m], gamma_e=gamma_e,
            use_dakeyo_tzz=use_dakeyo_tzz, Tp_dak_eV=d["Tp_dak_eV"][m],
        )
        E_vec = -np.cross(d["V_kms"][m] * 1e3, d["B_nT"][m] * 1e-9)
        k_list = []
        for j in range(3):
            ej = E_vec[:, j]
            sd = np.std(ej)
            if sd > 1e-15:
                k_list.append(float(np.mean(((ej - np.mean(ej)) / sd)**4) - 3.0))
        b["kurt_E"] = float(np.mean(k_list)) if k_list else 0.0
        b["sc"] = d["sc"]
        b["ymd"] = d["ymd"]
        b["live_Te_frac"] = float(has_live_Te[m].mean())
        if b["vR_kms"] > 800.0 or b["beta_p"] < 0.05:
            continue

        b["bR_va_kms"] = float(abs(b["BR_nT"]) * 1e-9 / np.sqrt(4e-7 * np.pi * M_PE * b["n_cm3"] * 1e6) / 1e3)
        b["cos_vb_abs"] = float(np.clip(abs(b["sigma_c"]) * (b["dv_kms"]**2 + b["db_kms"]**2) / (2.0 * b["dv_kms"] * b["db_kms"] + 1e-12), 0.0, 1.0))

        # Empirical measured electron heat flux (Halekas+23 Fig. 2 & Halekas+21 saturation-regulated)
        beta_e = b["beta_p"] * (b["Te_eV"] / max(b["Tp_eV"], 0.1))
        eqe_h23_base, eqe_h21 = empirical_halekas_qe_eV(
            b["Etot_exact_no_qe"], b["Te_eV"], b["vR_kms"], b["theta_BR_deg"], beta_e
        )
        # Flat specific q_e (matches Halekas+23 Fig. 1-2 flat trend inside 50 Rs and Rivera+25 Table 3)
        b["Eqe_meas_flat"] = eqe_h23_base
        # Radial decay outside 30 Rs: q_e|| ~ r^-2.5 * cos(theta_BR) => specific q_eR/(nvR) ~ (r/30)^-0.5 * cos(theta_BR)
        r_ref = 30.0
        decay_fac = ((max(b["r_Rs"], r_ref) / r_ref) ** -0.5) * np.cos(np.deg2rad(b["theta_BR_deg"]))
        b["Eqe_meas_r25"] = float(eqe_h23_base * min(1.0, decay_fac))
        b["Eqe_hal21_satreg"] = eqe_h21

        # Exact multi-species alpha-particle budget (p + alpha + e per amu)
        if compute_alphas:
            if d["sc"] == "PSP" and "n_alpha_cm3" in d:
                na_m = d["n_alpha_cm3"][m]
                va_m = d["V_alpha_kms"][m]
                Ta_m = d["T_alpha_eV"][m]
                Tpa_m = d["Tpar_alpha_eV"][m]
                Tpe_m = d["Tperp_alpha_eV"][m]
                oka = np.isfinite(na_m) & np.isfinite(va_m[:, 0]) & np.isfinite(Ta_m)
                if oka.mean() >= 0.3:
                    ahe_arr = np.clip(na_m / np.maximum(d["n_spi_cm3"][m], 1e-3), 0.0, 0.18)
                    ahe_med = float(np.nanmedian(ahe_arr[oka]))
                    ahe_use = np.where(oka, ahe_arr, ahe_med)
                    va_use = np.where(oka[:, None], va_m, d["V_kms"][m])
                    Ta_use = np.where(oka, Ta_m, float(np.nanmedian(Ta_m[oka])))
                    Tpa_use = np.where(oka & np.isfinite(Tpa_m), Tpa_m, Ta_use)
                    Tpe_use = np.where(oka & np.isfinite(Tpe_m), Tpe_m, Ta_use)
                    n_is_e = bool(d["has_sqtn"] and np.isfinite(d["n_qtn_cm3"][m]).mean() > 0.25)
                    ap = compute_multispecies_alpha_budget(
                        d["n_cm3"][m], d["V_kms"][m], d["B_nT"][m], d["Tp_eV"][m],
                        d["Tpar_eV"][m], d["Tperp_eV"][m], Te_arr[m], d["r_Rs"][m],
                        A_He=ahe_use, Va_kms=va_use, Ta_eV=Ta_use, Tpar_a_eV=Tpa_use, Tperp_a_eV=Tpe_use,
                        n_is_electron=n_is_e, gamma_e=gamma_e, Eqe_per_e_eV=b["Eqe_meas_r25"],
                    )
                    ap_eq = compute_multispecies_alpha_budget(
                        d["n_cm3"][m], d["V_kms"][m], d["B_nT"][m], d["Tp_eV"][m],
                        d["Tpar_eV"][m], d["Tperp_eV"][m], Te_arr[m], d["r_Rs"][m],
                        A_He=ahe_use, Va_kms=d["V_kms"][m], Ta_eV=Ta_use, Tpar_a_eV=Tpa_use, Tperp_a_eV=Tpe_use,
                        n_is_electron=n_is_e, gamma_e=gamma_e, Eqe_per_e_eV=b["Eqe_meas_r25"],
                    )
                    b["A_He_win"] = ap["A_He_mean"]
                    b["dv_ap_win"] = ap["dv_ap_kms"]
                    b["T_alpha_win"] = ap["T_alpha_eV"]
                    b["Etot_alpha_noqe"] = ap["Etot_alpha_no_qe_amu"]
                    b["Etot_alpha_meas_r25"] = ap["Etot_alpha_meas_qe_amu"]
                    b["Etot_alpha_thermo"] = ap["Etot_alpha_thermo_amu"]
                    b["Etot_alpha_eqspd_noqe"] = ap_eq["Etot_alpha_no_qe_amu"]
                else:
                    b["A_He_win"] = np.nan
                    b["dv_ap_win"] = np.nan
                    b["T_alpha_win"] = np.nan
                    b["Etot_alpha_noqe"] = b["Etot_exact_no_qe"]
                    b["Etot_alpha_meas_r25"] = b["Etot_exact_no_qe"] + b["Eqe_meas_r25"]
                    b["Etot_alpha_thermo"] = b["Etot_exact_full"]
                    b["Etot_alpha_eqspd_noqe"] = b["Etot_exact_no_qe"]
            else:
                # SolO PAS is proton-only: apply matched empirical A_He = solo_ahe_default,
                # Alfven-scaled drift dv_ap = 0.5 * vA along B, and T_alpha = 4 * Tp (plus equal-speed baseline)
                Bm_m = d["B_nT"][m]
                bn = np.linalg.norm(Bm_m, axis=1)
                bh_m = Bm_m / np.maximum(bn[:, None], 1e-12)
                pol_s = np.sign(b["BR_nT"]) if b["BR_nT"] != 0 else 1.0
                dv_so = 0.5 * b["vA_kms"]
                Va_so = d["V_kms"][m] + (pol_s * dv_so) * bh_m
                Ta_so = 4.0 * d["Tp_eV"][m]
                ap = compute_multispecies_alpha_budget(
                    d["n_cm3"][m], d["V_kms"][m], d["B_nT"][m], d["Tp_eV"][m],
                    d["Tpar_eV"][m], d["Tperp_eV"][m], Te_arr[m], d["r_Rs"][m],
                    A_He=solo_ahe_default, Va_kms=Va_so, Ta_eV=Ta_so,
                    n_is_electron=False, gamma_e=gamma_e, Eqe_per_e_eV=b["Eqe_meas_r25"],
                )
                ap_eq = compute_multispecies_alpha_budget(
                    d["n_cm3"][m], d["V_kms"][m], d["B_nT"][m], d["Tp_eV"][m],
                    d["Tpar_eV"][m], d["Tperp_eV"][m], Te_arr[m], d["r_Rs"][m],
                    A_He=solo_ahe_default, Va_kms=d["V_kms"][m], Ta_eV=3.5 * d["Tp_eV"][m],
                    n_is_electron=False, gamma_e=gamma_e, Eqe_per_e_eV=b["Eqe_meas_r25"],
                )
                b["A_He_win"] = solo_ahe_default
                b["dv_ap_win"] = ap["dv_ap_kms"]
                b["T_alpha_win"] = ap["T_alpha_eV"]
                b["Etot_alpha_noqe"] = ap["Etot_alpha_no_qe_amu"]
                b["Etot_alpha_meas_r25"] = ap["Etot_alpha_meas_qe_amu"]
                b["Etot_alpha_thermo"] = ap["Etot_alpha_thermo_amu"]
                b["Etot_alpha_eqspd_noqe"] = ap_eq["Etot_alpha_no_qe_amu"]
        else:
            b["A_He_win"] = np.nan
            b["dv_ap_win"] = np.nan
            b["T_alpha_win"] = np.nan
            b["Etot_alpha_noqe"] = b["Etot_exact_no_qe"]
            b["Etot_alpha_meas_r25"] = b["Etot_exact_no_qe"] + b["Eqe_meas_r25"]
            b["Etot_alpha_thermo"] = b["Etot_exact_full"]
            b["Etot_alpha_eqspd_noqe"] = b["Etot_exact_no_qe"]
        rows.append(b)
    return rows


def _summarize_numpy(arrs, idx_slices, c_qe):
    """Ultra-fast pure-NumPy equal-count bin summary."""
    r_out = []
    y_keys = [
        "E_step0_dak_plug", "E_win_dak_mean", "E_step1_nl_mean", "E_step2_cgl_mean",
        "E_step2a_alpha_noqe_mean", "E_step2a_alpha_eqspd_mean",
        "E_step2a_alpha_meas_r25_mean", "E_step2a_alpha_thermo_mean",
        "E_step3m_meas_qe_flat_mean", "E_step3m_meas_qe_r25_mean",
        "E_step3_qe_mean", "E_step4_favre_noqe", "E_step4_favre_meas_r25", "E_step4_favre_full",
    ]
    y_dict = {k: [] for k in y_keys}
    full_rows = []
    for sc_lbl, sl in idx_slices:
        r_m = float(np.mean(arrs["r_Rs"][sl]))
        v_arr = arrs["vR_kms"][sl] * 1e3
        v_m = float(np.mean(v_arr))
        Tp_m = float(np.mean(arrs["Tp_eV"][sl]))
        Te_m = float(np.mean(arrs["Te_eV"][sl]))
        dv_m = float(np.mean(arrs["dv_kms"][sl])) * 1e3
        db_m = float(np.mean(arrs["db_kms"][sl])) * 1e3
        bR_m = float(np.mean(arrs["bR_va_kms"][sl])) * 1e3
        cos_m = float(np.mean(arrs["cos_vb_abs"][sl]))
        Eg_m = -M_PE * GMSUN / (r_m * RSUN * EV)
        Ek_plug = 0.5 * M_PE * v_m**2 / EV
        ES0_plug = float(np.mean(arrs["ES0_dak"][sl]))
        Ew2_plug = (0.5 * M_PE * dv_m**2 + M_PE * db_m**2 + M_PE * dv_m * db_m * cos_m * bR_m / v_m) / EV
        E0 = Ek_plug + 2.5 * Tp_m + 2.5 * Te_m + Eg_m + ES0_plug + Ew2_plug

        E_wd = float(np.mean(arrs["Etot_dak"][sl]))
        E1 = float(np.mean(arrs["Ek_exact"][sl] + arrs["ES_exact"][sl] + arrs["EHp_iso"][sl] + arrs["EHe_ideal"][sl] + arrs["Eg_exact"][sl]))
        E2 = float(np.mean(arrs["Etot_exact_no_qe"][sl]))
        E2a = float(np.mean(arrs["Etot_alpha_noqe"][sl]))
        E2a_eq = float(np.mean(arrs["Etot_alpha_eqspd_noqe"][sl]))
        E2a_mr25 = float(np.mean(arrs["Etot_alpha_meas_r25"][sl]))
        E2a_th = float(np.mean(arrs["Etot_alpha_thermo"][sl]))
        E3m_flat = float(np.mean(arrs["Etot_exact_no_qe"][sl] + arrs["Eqe_meas_flat"][sl]))
        E3m_r25 = float(np.mean(arrs["Etot_exact_no_qe"][sl] + arrs["Eqe_meas_r25"][sl]))
        E3 = float(np.mean(arrs["Etot_exact_no_qe"][sl] + c_qe * arrs["Te_eV"][sl]))

        w = np.maximum(arrs["Fmass_1au"][sl], 1e-12)
        w = w / np.sum(w)
        Ek_fav = float(np.sum(w * arrs["Ek_exact"][sl]))
        ES_fav = float(np.sum(w * arrs["ES_exact"][sl]))
        EHp_fav = float(np.sum(w * arrs["EHp_cgl"][sl]))
        EHe_id_fav = float(np.sum(w * arrs["EHe_ideal"][sl]))
        Eqe_meas_r25_fav = float(np.sum(w * arrs["Eqe_meas_r25"][sl]))
        Eqe_fav = float(np.sum(w * (c_qe * arrs["Te_eV"][sl])))
        Eg_fav = float(np.sum(w * arrs["Eg_exact"][sl]))
        E4_noqe = Ek_fav + ES_fav + EHp_fav + EHe_id_fav + Eg_fav
        E4_meas_r25 = E4_noqe + Eqe_meas_r25_fav
        E4_full = E4_noqe + Eqe_fav

        r_out.append(r_m)
        y_dict["E_step0_dak_plug"].append(E0)
        y_dict["E_win_dak_mean"].append(E_wd)
        y_dict["E_step1_nl_mean"].append(E1)
        y_dict["E_step2_cgl_mean"].append(E2)
        y_dict["E_step2a_alpha_noqe_mean"].append(E2a)
        y_dict["E_step2a_alpha_eqspd_mean"].append(E2a_eq)
        y_dict["E_step2a_alpha_meas_r25_mean"].append(E2a_mr25)
        y_dict["E_step2a_alpha_thermo_mean"].append(E2a_th)
        y_dict["E_step3m_meas_qe_flat_mean"].append(E3m_flat)
        y_dict["E_step3m_meas_qe_r25_mean"].append(E3m_r25)
        y_dict["E_step3_qe_mean"].append(E3)
        y_dict["E_step4_favre_noqe"].append(E4_noqe)
        y_dict["E_step4_favre_meas_r25"].append(E4_meas_r25)
        y_dict["E_step4_favre_full"].append(E4_full)

        Ek_mean_v2 = 0.5 * M_PE * float(np.mean(v_arr**2)) / EV
        Ek_jensen = Ek_mean_v2 - Ek_plug
        Ek_cov = float(0.5 * M_PE * np.sum(w * v_arr**2) / EV) - Ek_mean_v2
        ahe_sl = arrs["A_He_win"][sl]
        dvap_sl = arrs["dv_ap_win"][sl]

        full_rows.append({
            "sc": sc_lbl, "n_win": int(len(sl)), "r_Rs": round(r_m, 2),
            "vR_kms": round(v_m / 1e3, 1), "n_cm3": round(float(np.mean(arrs["n_cm3"][sl])), 2),
            "Tp_eV": round(Tp_m, 2), "Tpar_eV": round(float(np.mean(arrs["Tpar_eV"][sl])), 2),
            "Tperp_eV": round(float(np.mean(arrs["Tperp_eV"][sl])), 2), "Te_eV": round(Te_m, 2),
            "A_He_med": round(float(np.nanmedian(ahe_sl)), 4) if np.isfinite(ahe_sl).any() else np.nan,
            "dv_ap_kms": round(float(np.nanmedian(dvap_sl)), 1) if np.isfinite(dvap_sl).any() else np.nan,
            "sigma_c_abs": round(float(np.mean(np.abs(arrs["sigma_c"][sl]))), 3),
            "rA_med": round(float(np.median(arrs["rA"][sl])), 3),
            "Fmass_1au": round(float(np.mean(arrs["Fmass_1au"][sl])), 2),
            "FabsBR_1au": round(float(np.mean(arrs["FabsBR_1au"][sl])), 3),
            "Ek_plug": round(Ek_plug, 2), "Ek_mean_v2": round(Ek_mean_v2, 2), "Ek_favre": round(Ek_fav, 2),
            "Ek_jensen_bias": round(Ek_jensen, 2), "Ek_cov_F_v2_bias": round(Ek_cov, 2),
            "EHp_cgl_fav": round(EHp_fav, 2), "dE_cgl_aniso": round(float(np.mean(arrs["dE_cgl_aniso"][sl])), 2),
            "EHe_ideal_fav": round(EHe_id_fav, 2),
            "Eqe_meas_r25_mean": round(float(np.mean(arrs["Eqe_meas_r25"][sl])), 2),
            "Eqe_thermo_fav": round(Eqe_fav, 2),
            "ES_exact_fav": round(ES_fav, 2), "Ew2_dak_mean": round(float(np.mean(arrs["Ew2_dak"][sl])), 2),
            "dE_EMK_nl_minus_dak": round(float(np.mean(arrs["dE_EMK_exact_minus_dak"][sl])), 2),
            "Eg_fav": round(Eg_fav, 2),
            "E_step0_dak_plug": round(E0, 2), "E_win_dak_mean": round(E_wd, 2),
            "E_step1_nl_mean": round(E1, 2), "E_step2_cgl_mean": round(E2, 2),
            "E_step2a_alpha_noqe_mean": round(E2a, 2), "E_step2a_alpha_eqspd_mean": round(E2a_eq, 2),
            "E_step2a_alpha_meas_r25_mean": round(E2a_mr25, 2), "E_step2a_alpha_thermo_mean": round(E2a_th, 2),
            "E_step3m_meas_qe_flat_mean": round(E3m_flat, 2), "E_step3m_meas_qe_r25_mean": round(E3m_r25, 2),
            "E_step3_qe_mean": round(E3, 2), "E_step4_favre_noqe": round(E4_noqe, 2),
            "E_step4_favre_meas_r25": round(E4_meas_r25, 2), "E_step4_favre_full": round(E4_full, 2),
        })
    return np.array(r_out), {k: np.array(v) for k, v in y_dict.items()}, pd.DataFrame(full_rows)


def bin_and_fit(df, n_bins_psp=10, n_bins_so=10, gamma_e=1.28, n_boot=300, seed=77):
    c_qe = gamma_e / (gamma_e - 1.0) - 2.5
    cols_num = [
        "r_Rs", "vR_kms", "n_cm3", "Tp_eV", "Tpar_eV", "Tperp_eV", "Te_eV",
        "dv_kms", "db_kms", "bR_va_kms", "cos_vb_abs", "sigma_c", "rA",
        "Fmass_1au", "FabsBR_1au", "ES0_dak", "Etot_dak", "Ek_exact", "ES_exact",
        "EHp_iso", "EHp_cgl", "EHe_ideal", "Eg_exact", "Etot_exact_no_qe",
        "dE_cgl_aniso", "Ew2_dak", "dE_EMK_exact_minus_dak",
        "Eqe_meas_flat", "Eqe_meas_r25", "A_He_win", "dv_ap_win",
        "Etot_alpha_noqe", "Etot_alpha_eqspd_noqe", "Etot_alpha_meas_r25", "Etot_alpha_thermo",
    ]
    psp = df[df["sc"] == "PSP"].sort_values("r_Rs").reset_index(drop=True)
    so = df[df["sc"] == "SolO"].sort_values("r_Rs").reset_index(drop=True)
    comb = pd.concat([psp, so], ignore_index=True)
    n_p = len(psp)
    arrs = {c: comb[c].values.astype(np.float64) for c in cols_num}

    def make_slices(idx_p, idx_s):
        sl = []
        if n_bins_psp > 0 and len(idx_p) >= n_bins_psp * 3:
            order_p = idx_p[np.argsort(arrs["r_Rs"][idx_p])]
            edges = np.linspace(0, len(order_p), n_bins_psp + 1, dtype=int)
            for i in range(n_bins_psp):
                if edges[i + 1] > edges[i]:
                    sl.append(("PSP", order_p[edges[i]:edges[i + 1]]))
        if n_bins_so > 0 and len(idx_s) >= n_bins_so * 3:
            order_s = idx_s[np.argsort(arrs["r_Rs"][idx_s])]
            edges = np.linspace(0, len(order_s), n_bins_so + 1, dtype=int)
            for i in range(n_bins_so):
                if edges[i + 1] > edges[i]:
                    sl.append(("SolO", order_s[edges[i]:edges[i + 1]]))
        return sl

    idx_p0 = np.arange(0, n_p)
    idx_s0 = np.arange(n_p, len(comb))
    r_arr, y_dict, bdf = _summarize_numpy(arrs, make_slices(idx_p0, idx_s0), c_qe)

    def fit_one(r, y):
        ok = (r > 0) & (y > 0)
        if ok.sum() < 3:
            return np.nan, np.nan, np.nan
        sl, _ = np.polyfit(np.log(r[ok]), np.log(y[ok]), 1)
        pct_fit = ((r[ok][-1] / r[ok][0])**sl - 1.0) * 100.0
        pct_end = (y[ok][-1] - y[ok][0]) / y[ok][0] * 100.0
        return float(sl), float(pct_fit), float(pct_end)

    cols_track = list(y_dict.keys())
    summary = {}
    for c in cols_track:
        sl, pf, pe = fit_one(r_arr, y_dict[c])
        summary[c] = {"slope_r": round(sl, 4), "rel_change_fit_pct": round(pf, 2), "rel_change_end_pct": round(pe, 2)}

    rng = np.random.default_rng(seed)
    p_day_groups = [np.where(psp["ymd"].values == y)[0] for y in psp["ymd"].unique()] if n_p > 0 else []
    s_day_groups = [n_p + np.where(so["ymd"].values == y)[0] for y in so["ymd"].unique()] if len(so) > 0 else []
    boot_sl = {c: [] for c in cols_track}
    boot_pf = {c: [] for c in cols_track}
    for _ in range(n_boot):
        ip = np.concatenate([p_day_groups[i] for i in rng.integers(0, len(p_day_groups), len(p_day_groups))]) if (p_day_groups and n_bins_psp > 0) else np.array([], dtype=int)
        is_ = np.concatenate([s_day_groups[i] for i in rng.integers(0, len(s_day_groups), len(s_day_groups))]) if (s_day_groups and n_bins_so > 0) else np.array([], dtype=int)
        sls = make_slices(ip, is_)
        if len(sls) < 4:
            continue
        rb, yb, _ = _summarize_numpy(arrs, sls, c_qe)
        for c in cols_track:
            sl, pf, _ = fit_one(rb, yb[c])
            if np.isfinite(sl):
                boot_sl[c].append(sl)
                boot_pf[c].append(pf)

    for c in cols_track:
        if len(boot_sl[c]) > 10:
            summary[c]["slope_sd"] = round(float(np.std(boot_sl[c], ddof=1)), 4)
            summary[c]["rel_change_fit_sd"] = round(float(np.std(boot_pf[c], ddof=1)), 2)
            summary[c]["rel_change_fit_ci95"] = [
                round(float(np.percentile(boot_pf[c], 2.5)), 2),
                round(float(np.percentile(boot_pf[c], 97.5)), 2),
            ]
    return bdf, summary


def analyze_coho1hr_6yr_sampling():
    def load_all(prefix):
        a = np.vstack([np.loadtxt(os.path.join(COHO_ROOT, f"{prefix}_merged_hr{y}.txt")) for y in range(2020, 2026)])
        r_Rs = np.where(a[:, 3] < 900, a[:, 3] * RS_PER_AU, np.nan)
        v = np.where(a[:, 13] < 9000, a[:, 13], np.nan)
        n = np.where(a[:, 16] < 9000, a[:, 16], np.nan)
        return pd.DataFrame({"r_Rs": r_Rs, "v": v, "n": n, "r_au": r_Rs / RS_PER_AU}).dropna()

    psp = load_all("psp")
    so = load_all("solo")
    rows = []
    for sc, df, edges in [("PSP", psp[psp["r_Rs"] < 58], [14, 25, 35, 45, 58]),
                          ("SolO", so[so["r_Rs"] >= 58], [58, 85, 115, 145, 175, 215])]:
        g = df[(df["v"] > 120) & (df["v"] < 800) & (df["n"] > 0.1)]
        for r0, r1 in zip(edges[:-1], edges[1:]):
            s = g[(g["r_Rs"] >= r0) & (g["r_Rs"] < r1)]
            if len(s) < 20:
                continue
            v_ms = s["v"].values * 1e3
            F = s["n"].values * v_ms * (s["r_au"].values**2)
            w = F / np.sum(F)
            ek_plug = 0.5 * M_PE * (np.mean(v_ms)**2) / EV
            ek_mean = 0.5 * M_PE * np.mean(v_ms**2) / EV
            ek_fav = 0.5 * M_PE * np.sum(w * v_ms**2) / EV
            q80 = np.percentile(F, 80)
            m_q = F <= q80
            wq = F[m_q] / np.sum(F[m_q])
            ek_fav_nosir = 0.5 * M_PE * np.sum(wq * v_ms[m_q]**2) / EV
            rows.append({
                "sc": sc, "r_bin_Rs": f"{r0}-{r1}", "r_mean_Rs": round(float(s["r_Rs"].mean()), 1),
                "n_hr": int(len(s)), "v_mean_kms": round(float(s["v"].mean()), 1),
                "Ek_plug_eV": round(float(ek_plug), 1), "Ek_mean_v2_eV": round(float(ek_mean), 1),
                "Ek_favre_eV": round(float(ek_fav), 1), "Ek_jensen_eV": round(float(ek_mean - ek_plug), 1),
                "Ek_cov_F_v2_eV": round(float(ek_fav - ek_mean), 1),
                "Ek_favre_noSIR_eV": round(float(ek_fav_nosir), 1),
                "frac_fast_gt450": round(float((s["v"] > 450).mean()), 3),
            })
    return rows


def main():
    eph_psp = load_ephemeris("psp")
    eph_solo = load_ephemeris("solo")
    Te_fit = json.load(open(os.path.join(SCRIPT_DIR, "conjunction_budget_results.json")))["live_sqtn_Te_fit"]

    print(f"Loading exact unbiased chronological manifest: {len(PSP_STAT_DAYS)} PSP days + {len(SOLO_STAT_DAYS)} SolO days (plus all {len(PSP_DAYS)}+{len(SOLO_DAYS)} sensitivity check)...")
    psp_days_4, psp_days_1m, loaded_psp_ymds = [], [], []
    psp_all_4 = []
    stat_psp_set = set(PSP_STAT_DAYS)
    for ymd in PSP_DAYS:
        d4 = load_psp_day(ymd, use_mag4=True, eph=eph_psp)
        if d4 is not None:
            psp_all_4.append(d4)
            if ymd in stat_psp_set:
                psp_days_4.append(d4)
                loaded_psp_ymds.append(ymd)
        if ymd in stat_psp_set:
            d1 = load_psp_day(ymd, use_mag4=False, eph=eph_psp)
            if d1 is not None:
                psp_days_1m.append(d1)

    so_days, loaded_so_ymds = [], []
    so_all = []
    stat_so_set = set(SOLO_STAT_DAYS)
    for ymd in SOLO_DAYS:
        ds = load_solo_day(ymd, eph=eph_solo)
        if ds is not None:
            so_all.append(ds)
            if ymd in stat_so_set:
                so_days.append(ds)
                loaded_so_ymds.append(ymd)

    print(f"Loaded unbiased chronological: PSP(mag4)={len(psp_days_4)}, PSP(mag1m)={len(psp_days_1m)}, SolO={len(so_days)} days (full pool: {len(psp_all_4)}+{len(so_all)}).")

    # Estimate median live PSP A_He across the dataset to anchor SolO matched A_He consistently
    ahe_samples = []
    for d in psp_days_4:
        ok = np.isfinite(d["n_alpha_cm3"]) & (d["n_spi_cm3"] > 0)
        if ok.sum() > 20:
            ahe_samples.append(np.clip(d["n_alpha_cm3"][ok] / d["n_spi_cm3"][ok], 0.0, 0.18))
    psp_med_ahe = float(np.nanmedian(np.concatenate(ahe_samples))) if ahe_samples else 0.032
    print(f"Live PSP median A_He across {len(ahe_samples)} days = {psp_med_ahe:.4f}")

    def build_df(psp_list, so_list, tau_scale=1.0, fixed_tau_sec=None, gamma_e=1.28,
                 use_dakeyo_tzz=False, kurt_filter=True, compute_alphas=True):
        rows = []
        for d in psp_list + so_list:
            rows.extend(segment_day_windows(
                d, Te_fit, tau_scale=tau_scale, fixed_tau_sec=fixed_tau_sec,
                gamma_e=gamma_e, use_dakeyo_tzz=use_dakeyo_tzz,
                compute_alphas=compute_alphas, solo_ahe_default=psp_med_ahe,
            ))
        df = pd.DataFrame(rows)
        if kurt_filter:
            df = df[(df["kurt_E"] >= -1.0) & (df["kurt_E"] <= 2.7)].reset_index(drop=True)
        return df

    # 1. Headline high-cadence dataset
    df_all = build_df(psp_days_4, so_days, tau_scale=1.0, gamma_e=1.28, kurt_filter=True, compute_alphas=True)
    print(f"\n1. Headline dataset (mag4): N={len(df_all)} windows (PSP={(df_all['sc']=='PSP').sum()}, SolO={(df_all['sc']=='SolO').sum()})")
    print(f"   PSP median rA = {df_all[df_all['sc']=='PSP']['rA'].median():.3f}, SolO median rA = {df_all[df_all['sc']=='SolO']['rA'].median():.3f}")
    print(f"   PSP mean vR = {df_all[df_all['sc']=='PSP']['vR_kms'].mean():.1f} km/s, SolO mean vR = {df_all[df_all['sc']=='SolO']['vR_kms'].mean():.1f} km/s")
    print(f"   PSP median dv_ap = {df_all[df_all['sc']=='PSP']['dv_ap_win'].median():.1f} km/s, SolO model dv_ap = {df_all[df_all['sc']=='SolO']['dv_ap_win'].median():.1f} km/s")

    bdf_all, sum_all = bin_and_fit(df_all, n_bins_psp=10, n_bins_so=10, gamma_e=1.28, n_boot=300)
    bdf_all.to_csv(os.path.join(SCRIPT_DIR, "statistical_radial_bins.csv"), index=False)

    print("\n=== UNSTRATIFIED CAUSAL DECOMPOSITION (20 BINS, FULL 4 Sa/cyc PSP MAG) ===")
    for k, v in sum_all.items():
        print(f"  {k:28s}: r^{v['slope_r']:+.4f}±{v.get('slope_sd',0):.4f} | fit dE={v['rel_change_fit_pct']:+6.2f}±{v.get('rel_change_fit_sd',0):5.2f}% (end={v['rel_change_end_pct']:+6.2f}%)")

    # 2. PSP-ONLY LIVE SQTN BUDGET (all years 2020-2024 AND Dakeyo+26 Sec. 4.2 E4-E13 2020-2022 subset)
    df_psp_live = df_all[(df_all["sc"] == "PSP") & (df_all["live_Te_frac"] >= 0.8)].reset_index(drop=True)
    bdf_psp_live, sum_psp_live = bin_and_fit(df_psp_live, n_bins_psp=10, n_bins_so=0, gamma_e=1.28, n_boot=300)

    df_psp_e4_13 = df_psp_live[(df_psp_live["ymd"] <= "20220930") & (df_psp_live["r_Rs"] <= 50.0)].reset_index(drop=True)
    _, sum_psp_e4_13 = bin_and_fit(df_psp_e4_13, n_bins_psp=8, n_bins_so=0, gamma_e=1.28, n_boot=300)

    print(f"\n=== PSP-ONLY LIVE-SQTN (ALL: N={len(df_psp_live)}, r={df_psp_live['r_Rs'].min():.1f}-{df_psp_live['r_Rs'].max():.1f} Rs) ===")
    for k in ["E_step0_dak_plug", "E_step2_cgl_mean", "E_step2a_alpha_noqe_mean", "E_step3m_meas_qe_r25_mean", "E_step3_qe_mean", "E_step4_favre_noqe", "E_step4_favre_full"]:
        v = sum_psp_live[k]
        print(f"  {k:28s}: r^{v['slope_r']:+.4f}±{v.get('slope_sd',0):.4f} | fit dE={v['rel_change_fit_pct']:+6.2f}±{v.get('rel_change_fit_sd',0):5.2f}%")

    print(f"\n=== PSP-ONLY E4-E13 SUBSET (Dakeyo+26 Sec. 4.2 check, N={len(df_psp_e4_13)}) ===")
    for k in ["E_step2_cgl_mean", "E_step3m_meas_qe_r25_mean", "E_step3_qe_mean"]:
        v = sum_psp_e4_13[k]
        print(f"  {k:28s}: r^{v['slope_r']:+.4f}±{v.get('slope_sd',0):.4f} | fit dE={v['rel_change_fit_pct']:+6.2f}±{v.get('rel_change_fit_sd',0):5.2f}%")

    # 3. Wind-family & SIR stratification
    med_fm_psp = df_all[df_all["sc"] == "PSP"]["Fmass_1au"].median()
    med_fm_so = df_all[df_all["sc"] == "SolO"]["Fmass_1au"].median()
    no_sir = (((df_all["sc"] == "PSP") & (df_all["Fmass_1au"] <= 1.5 * med_fm_psp))
              | ((df_all["sc"] == "SolO") & (df_all["Fmass_1au"] <= 1.5 * med_fm_so)))
    _, sum_nosir = bin_and_fit(df_all[no_sir].reset_index(drop=True), n_bins_psp=8, n_bins_so=8, gamma_e=1.28, n_boot=250)

    strat_results = {"no_SIR_compression": sum_nosir}
    for q_name, q_lo, q_hi in [("family_Q1_slow", 0.0, 1/3), ("family_Q2_interm", 1/3, 2/3), ("family_Q3_fast", 2/3, 1.0)]:
        picked = []
        for sc_name, nb in [("PSP", 6), ("SolO", 6)]:
            sub_sc = df_all[df_all["sc"] == sc_name].sort_values("r_Rs").reset_index(drop=True)
            edges = np.linspace(0, len(sub_sc), nb + 1, dtype=int)
            for i in range(nb):
                ch = sub_sc.iloc[edges[i]:edges[i + 1]]
                lo, hi = ch["vR_kms"].quantile(q_lo), ch["vR_kms"].quantile(q_hi)
                picked.append(ch[(ch["vR_kms"] >= lo) & (ch["vR_kms"] <= hi)])
        df_q = pd.concat(picked, ignore_index=True)
        _, sum_q = bin_and_fit(df_q, n_bins_psp=6, n_bins_so=6, gamma_e=1.28, n_boot=250)
        strat_results[q_name] = sum_q

    for a_name, mask in [("low_alfvenicity_sc_lt_0p6", df_all["sigma_c"].abs() < 0.6),
                         ("high_alfvenicity_sc_ge_0p6", df_all["sigma_c"].abs() >= 0.6)]:
        _, sum_a = bin_and_fit(df_all[mask].reset_index(drop=True), n_bins_psp=6, n_bins_so=6, gamma_e=1.28, n_boot=250)
        strat_results[a_name] = sum_a

    print("\n=== WIND-FAMILY & SIR STRATIFICATION ===")
    for name, s in strat_results.items():
        s0, s2, s3m, s3 = s["E_step0_dak_plug"], s["E_step2_cgl_mean"], s["E_step3m_meas_qe_r25_mean"], s["E_step3_qe_mean"]
        print(f"  {name:28s}: Dak={s0['rel_change_fit_pct']:+5.1f}% | no_qe={s2['rel_change_fit_pct']:+5.1f}% | "
              f"meas_r25={s3m['rel_change_fit_pct']:+5.1f}% | Qext0={s3['rel_change_fit_pct']:+5.1f}±{s3.get('rel_change_fit_sd',0):4.1f}%")

    # 4. CONVERGENCE & SENSITIVITY TABLES
    print("\n=== CONVERGENCE & SENSITIVITY TABLES ===")
    conv = {"cadence_convergence": {}, "tau_convergence": {}, "nbins_convergence": {}, "gamma_e_sensitivity": {}, "calibration_sensitivity": {}}

    df_1m = build_df(psp_days_1m, so_days, tau_scale=1.0, gamma_e=1.28, kurt_filter=True, compute_alphas=False)
    _, sum_1m = bin_and_fit(df_1m, n_bins_psp=10, n_bins_so=10, gamma_e=1.28, n_boot=200)
    conv["cadence_convergence"] = {
        "psp_mag1m_60s": {
            "psp_med_rA": round(float(df_1m[df_1m["sc"] == "PSP"]["rA"].median()), 3),
            "psp_mean_Ew2_eV": round(float(df_1m[df_1m["sc"] == "PSP"]["Ew2_dak"].mean()), 2),
            "psp_mean_ES_eV": round(float(df_1m[df_1m["sc"] == "PSP"]["ES_exact"].mean()), 2),
            "dak_plug_pct": sum_1m["E_step0_dak_plug"]["rel_change_fit_pct"],
            "exact_noqe_pct": sum_1m["E_step2_cgl_mean"]["rel_change_fit_pct"],
            "exact_favre_full_pct": sum_1m["E_step4_favre_full"]["rel_change_fit_pct"],
        },
        "psp_mag4_0p22s": {
            "psp_med_rA": round(float(df_all[df_all["sc"] == "PSP"]["rA"].median()), 3),
            "psp_mean_Ew2_eV": round(float(df_all[df_all["sc"] == "PSP"]["Ew2_dak"].mean()), 2),
            "psp_mean_ES_eV": round(float(df_all[df_all["sc"] == "PSP"]["ES_exact"].mean()), 2),
            "dak_plug_pct": sum_all["E_step0_dak_plug"]["rel_change_fit_pct"],
            "exact_noqe_pct": sum_all["E_step2_cgl_mean"]["rel_change_fit_pct"],
            "exact_favre_full_pct": sum_all["E_step4_favre_full"]["rel_change_fit_pct"],
        },
    }

    for tag, kw in [("0.5*tau_inj", dict(tau_scale=0.5)),
                    ("1.0*tau_inj (headline)", dict(tau_scale=1.0)),
                    ("2.0*tau_inj", dict(tau_scale=2.0)),
                    ("fixed_60min", dict(fixed_tau_sec=3600.0))]:
        dft = build_df(psp_days_4, so_days, gamma_e=1.28, kurt_filter=True, compute_alphas=False, **kw)
        _, st = bin_and_fit(dft, n_bins_psp=10, n_bins_so=10, gamma_e=1.28, n_boot=150)
        conv["tau_convergence"][tag] = {
            "n_win": int(len(dft)),
            "dak_plug_pct": st["E_step0_dak_plug"]["rel_change_fit_pct"],
            "exact_noqe_pct": st["E_step2_cgl_mean"]["rel_change_fit_pct"],
            "exact_unw_full_pct": st["E_step3_qe_mean"]["rel_change_fit_pct"],
            "exact_favre_full_pct": st["E_step4_favre_full"]["rel_change_fit_pct"],
        }

    for nb in [5, 8, 10, 15]:
        _, sb = bin_and_fit(df_all, n_bins_psp=nb, n_bins_so=nb, gamma_e=1.28, n_boot=150)
        conv["nbins_convergence"][f"{2*nb}_bins"] = {
            "dak_plug_pct": sb["E_step0_dak_plug"]["rel_change_fit_pct"],
            "exact_noqe_pct": sb["E_step2_cgl_mean"]["rel_change_fit_pct"],
            "exact_unw_full_pct": sb["E_step3_qe_mean"]["rel_change_fit_pct"],
            "exact_favre_full_pct": sb["E_step4_favre_full"]["rel_change_fit_pct"],
        }

    for ge in [1.18, 1.23, 1.28, 1.33, 5/3]:
        _, sg = bin_and_fit(df_all, n_bins_psp=10, n_bins_so=10, gamma_e=ge, n_boot=150)
        conv["gamma_e_sensitivity"][f"gamma_e={ge:.3f}"] = {
            "exact_unw_full_pct": sg["E_step3_qe_mean"]["rel_change_fit_pct"],
            "exact_favre_full_pct": sg["E_step4_favre_full"]["rel_change_fit_pct"],
        }

    for tag, kw in [("dakeyo_Tzz_half", dict(use_dakeyo_tzz=True, kurt_filter=True)),
                    ("no_kurtosis_filter", dict(use_dakeyo_tzz=False, kurt_filter=False))]:
        dfc = build_df(psp_days_4, so_days, tau_scale=1.0, gamma_e=1.28, compute_alphas=False, **kw)
        _, sc_res = bin_and_fit(dfc, n_bins_psp=10, n_bins_so=10, gamma_e=1.28, n_boot=150)
        conv["calibration_sensitivity"][tag] = {
            "n_win": int(len(dfc)),
            "dak_plug_pct": sc_res["E_step0_dak_plug"]["rel_change_fit_pct"],
            "exact_noqe_pct": sc_res["E_step2_cgl_mean"]["rel_change_fit_pct"],
            "exact_favre_full_pct": sc_res["E_step4_favre_full"]["rel_change_fit_pct"],
        }

    # Day-sampling sensitivity: compare unbiased 44+64 vs combined 60+76 pool (including targeted conjunction/FRS days)
    df_comb_all = build_df(psp_all_4, so_all, tau_scale=1.0, gamma_e=1.28, kurt_filter=True, compute_alphas=True)
    _, sum_comb_all = bin_and_fit(df_comb_all, n_bins_psp=10, n_bins_so=10, gamma_e=1.28, n_boot=200)
    conv["day_sampling_sensitivity"] = {
        "unbiased_chronological_44psp_64solo": {
            "n_win": int(len(df_all)),
            "psp_mean_vR_kms": round(float(df_all[df_all["sc"] == "PSP"]["vR_kms"].mean()), 1),
            "solo_mean_vR_kms": round(float(df_all[df_all["sc"] == "SolO"]["vR_kms"].mean()), 1),
            "dak_plug_pct": sum_all["E_step0_dak_plug"]["rel_change_fit_pct"],
            "exact_noqe_pct": sum_all["E_step2_cgl_mean"]["rel_change_fit_pct"],
            "alpha_noqe_pct": sum_all["E_step2a_alpha_noqe_mean"]["rel_change_fit_pct"],
            "alpha_meas_r25_pct": sum_all["E_step2a_alpha_meas_r25_mean"]["rel_change_fit_pct"],
            "exact_thermo_Qext0_pct": sum_all["E_step3_qe_mean"]["rel_change_fit_pct"],
        },
        "combined_with_conj_days_60psp_76solo": {
            "n_win": int(len(df_comb_all)),
            "psp_mean_vR_kms": round(float(df_comb_all[df_comb_all["sc"] == "PSP"]["vR_kms"].mean()), 1),
            "solo_mean_vR_kms": round(float(df_comb_all[df_comb_all["sc"] == "SolO"]["vR_kms"].mean()), 1),
            "dak_plug_pct": sum_comb_all["E_step0_dak_plug"]["rel_change_fit_pct"],
            "exact_noqe_pct": sum_comb_all["E_step2_cgl_mean"]["rel_change_fit_pct"],
            "alpha_noqe_pct": sum_comb_all["E_step2a_alpha_noqe_mean"]["rel_change_fit_pct"],
            "alpha_meas_r25_pct": sum_comb_all["E_step2a_alpha_meas_r25_mean"]["rel_change_fit_pct"],
            "exact_thermo_Qext0_pct": sum_comb_all["E_step3_qe_mean"]["rel_change_fit_pct"],
        },
    }

    coho_6yr = analyze_coho1hr_6yr_sampling()

    out = {
        "sample_definition": "Purely chronologically evenly-spaced 44 PSP days (2020-2024, 100% live SQTN & alphas) + 64 SolO days (2021-2024), strictly disjoint from targeted conjunction/FRS days (combined 60+76 check in convergence_and_sensitivity.day_sampling_sensitivity).",
        "n_days": {"psp_mag4": len(psp_days_4), "solo": len(so_days)},
        "exact_days_used": {"psp": loaded_psp_ymds, "solo": loaded_so_ymds},
        "psp_live_median_A_He": round(psp_med_ahe, 4),
        "n_windows_headline": {"total": int(len(df_all)), "psp": int((df_all["sc"] == "PSP").sum()), "solo": int((df_all["sc"] == "SolO").sum())},
        "unstratified_20bins_summary": sum_all,
        "psp_only_live_sqtn_summary": sum_psp_live,
        "psp_only_e4_13_dakeyo_sec42_check": sum_psp_e4_13,
        "stratified_summaries": strat_results,
        "convergence_and_sensitivity": conv,
        "coho1hr_6yr_sampling_audit": coho_6yr,
        "radial_bins_table": bdf_all.to_dict(orient="records"),
        "psp_live_sqtn_bins_table": bdf_psp_live.to_dict(orient="records"),
    }
    out_path = os.path.join(SCRIPT_DIR, "statistical_budget_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
