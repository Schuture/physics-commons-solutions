#!/usr/bin/env python3
"""
Part B1: Live Multi-Spacecraft Conjunction & Fast-Radial-Scan Energy Budget Audit for PC-000993.

1. Calibrates the live empirical PSP SQTN electron temperature law Te(r, v) across the exact
   fixed PSP_DAYS manifest from download_cdfs.py (no arbitrary local-folder globbing).
2. Audits 10 mapped solar-wind streams spanning 6 distinct PSP-SolO Parker-spiral conjunctions
   (2021-2024: slow non-Alfvenic, slow Alfvenic, fast) PLUS 3 PSP-only Fast Radial Scans.
3. Explicitly tests electron heat flux against PSP measurements (Rivera et al. 2025 Table 3 &
   Sec. 3.2, Halekas et al. 2021/2023 empirical scalings, and live SPDF SPAN-e L3 PADs),
   reporting conservation under (a) q_e = 0, (b) measured q_e (flat and r^-2.5 cos(theta_BR)
   decay, plus q_e_SolO=0 bound), and (c) the Q_e^ext = 0 thermodynamic closure assumption.
4. Includes exact multi-species (proton + alpha + electron) per-amu energy budgets using live
   PSP SPAN-i L3 alpha moments (spi_sf0a_l3_mom), Rivera et al. (2025) measured SolO alphas
   for E11 benchmarks, and bracketed SolO drift/zero-drift/equal-speed alpha models.
5. Reports BOTH the proton-only AND combined (proton + electron heat-supply) heating vs.
   bulk-acceleration splits, plus Rivera+25 surface-referenced gravity normalization check.

Run:
    OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 python3 analyze_conjunctions.py
"""
import json
import os
from datetime import datetime, timezone

import numpy as np

from cdf_loader import (
    EV, GMSUN, KB, MP, M_PE, RSUN, RS_PER_AU, OMEGA_SID_DEG_HR,
    compute_multispecies_alpha_budget, compute_spe_pad_flux_diag,
    compute_window_budget, empirical_halekas_qe_eV,
    load_ephemeris, load_psp_day, load_solo_day,
)
from download_cdfs import PSP_DAYS

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))


def utc_ts(s):
    return datetime.strptime(s, "%Y-%m-%d %H:%M").replace(tzinfo=timezone.utc).timestamp()


def fit_live_psp_sqtn_Te(eph_psp):
    """
    Fit live Te(r, v) = A * (r/Rs)^a * (v/300)^b AND local polytropic index
    gamma_e = 1 + d ln Te / d ln n directly from the fixed PSP_DAYS manifest.
    """
    r_all, v_all, n_all, Te_all = [], [], [], []
    n_sqtn_days = 0
    for ymd in PSP_DAYS:
        d = load_psp_day(ymd, use_mag4=False, eph=eph_psp)
        if d is None or not d["has_sqtn"]:
            continue
        ok = np.isfinite(d["Te_eV"]) & (d["Te_eV"] > 2.0) & (d["Te_eV"] < 200.0) & np.isfinite(d["n_qtn_cm3"])
        if ok.sum() < 50:
            continue
        n_sqtn_days += 1
        sl = np.where(ok)[0][::20]
        r_all.append(d["r_Rs"][sl])
        v_all.append(d["V_kms"][sl, 0])
        n_all.append(d["n_qtn_cm3"][sl])
        Te_all.append(d["Te_eV"][sl])

    r = np.concatenate(r_all)
    v = np.concatenate(v_all)
    n = np.concatenate(n_all)
    Te = np.concatenate(Te_all)

    X = np.column_stack([np.ones_like(r), np.log(r), np.log(v / 300.0)])
    beta, _, _, _ = np.linalg.lstsq(X, np.log(Te), rcond=None)
    pred = X @ beta
    rms_log = float(np.std(np.log(Te) - pred))

    Xn = np.column_stack([np.ones_like(n), np.log(n)])
    bn_all, _, _, _ = np.linalg.lstsq(Xn, np.log(Te), rcond=None)
    gamma_e_all = float(1.0 + bn_all[1])
    slow = v < 300.0
    fast = v > 380.0
    bn_s, _, _, _ = np.linalg.lstsq(Xn[slow], np.log(Te[slow]), rcond=None)
    bn_f, _, _, _ = np.linalg.lstsq(Xn[fast], np.log(Te[fast]), rcond=None)

    Xr = np.column_stack([np.ones_like(r), np.log(r)])
    br_tv, _, _, _ = np.linalg.lstsq(Xr, np.log(Te / v), rcond=None)

    return {
        "n_sqtn_days": int(n_sqtn_days),
        "n_samples": int(len(r)),
        "r_min_Rs": float(r.min()),
        "r_max_Rs": float(r.max()),
        "Te_rv_fit": {
            "A_eV_at_1Rs_300kms": float(np.exp(beta[0])),
            "alpha_r": float(beta[1]),
            "beta_v": float(beta[2]),
            "rms_frac_scatter": float(np.expm1(rms_log)),
        },
        "Te_over_v_powerlaw": {
            "logA": float(br_tv[0]),
            "slope_r": float(br_tv[1]),
        },
        "gamma_e_live_sqtn": {
            "all": gamma_e_all,
            "slow_v_lt_300": float(1.0 + bn_s[1]),
            "fast_v_gt_380": float(1.0 + bn_f[1]),
        },
    }


def predict_Te_eV(r_Rs, v_kms, Te_fit, anchor_Te_eV=None, anchor_n=None, target_n=None, gamma_e=1.28):
    if anchor_Te_eV is not None and anchor_n is not None and target_n is not None:
        return anchor_Te_eV * (target_n / anchor_n) ** (gamma_e - 1.0)
    p = Te_fit["Te_rv_fit"]
    return p["A_eV_at_1Rs_300kms"] * (r_Rs ** p["alpha_r"]) * ((v_kms / 300.0) ** p["beta_v"])


def slice_days(days_list, t0, t1, loader_fn):
    chunks = []
    for ymd in days_list:
        d = loader_fn(ymd)
        if d is None:
            continue
        m = (d["t"] >= t0) & (d["t"] <= t1)
        if m.sum() == 0:
            continue
        sub = {k: (v[m] if isinstance(v, np.ndarray) and len(v) == len(d["t"]) else v) for k, v in d.items()}
        chunks.append(sub)
    if not chunks:
        return None
    out = {}
    for k in chunks[0]:
        if isinstance(chunks[0][k], np.ndarray):
            out[k] = np.concatenate([c[k] for c in chunks], axis=0)
        else:
            out[k] = chunks[0][k]
    return out


def block_bootstrap_budget(sub, Te_arr, gamma_e=1.28, n_boot=400, block_sec=600.0, seed=123):
    t = sub["t"]
    n_pts = len(t)
    b_ids = np.floor((t - t[0]) / block_sec).astype(int)
    uniq = np.unique(b_ids)
    blocks = [np.where(b_ids == u)[0] for u in uniq if np.sum(b_ids == u) >= 3]
    if len(blocks) < 3:
        blocks = np.array_split(np.arange(n_pts), min(8, max(2, n_pts // 5)))

    rng = np.random.default_rng(seed)
    keys = ["Etot_dak", "Etot_exact_no_qe", "Etot_exact_full", "Ek_exact", "ES_exact",
            "EHp_cgl", "EHe_ideal", "Eqe_thermo", "Eg_exact", "Ew2_dak", "dE_EMK_exact_minus_dak",
            "Fmass_1au", "FBR_1au", "vR_kms", "Tpar_eV", "Tperp_eV", "n_cm3", "Bmag_nT"]
    samples = {k: np.empty(n_boot) for k in keys}
    nb = len(blocks)
    for ib in range(n_boot):
        pick = rng.integers(0, nb, size=nb)
        idx = np.concatenate([blocks[p] for p in pick])
        res = compute_window_budget(
            sub["n_cm3"][idx], sub["V_kms"][idx], sub["B_nT"][idx],
            sub["Tp_eV"][idx], sub["Tpar_eV"][idx], sub["Tperp_eV"][idx],
            Te_arr[idx], sub["r_Rs"][idx], gamma_e=gamma_e
        )
        for k in keys:
            samples[k][ib] = res[k]
    ci = {}
    for k in keys:
        ci[k] = {
            "sd": float(np.std(samples[k], ddof=1)),
            "lo95": float(np.percentile(samples[k], 2.5)),
            "hi95": float(np.percentile(samples[k], 97.5)),
        }
    return ci


def compute_heating_vs_acceleration(b1, b2, gamma_e=1.28):
    """
    Exact two-point radial partition between particle heating and bulk acceleration from r1 -> r2.
    Reports BOTH:
      (1) Proton-only heating vs. bulk acceleration: H_p / (dE_mech + H_p), and
      (2) Combined proton + electron heat-supply vs. bulk acceleration:
          (H_p + H_e_req) / (dE_mech + H_p + H_e_req),
    where H_e_req = (3/2) dTe - int Te d(ln n) = -Delta(q_eR/(n v_R)) + int (Q_e^ext/(n v_R)) dr
    is the total non-adiabatic electron heat supply (conductive + local heating).
    """
    r1, r2 = b1["r_Rs"], b2["r_Rs"]
    n1, n2 = b1["n_cm3"], b2["n_cm3"]
    B1, B2 = b1["Bmag_nT"], b2["Bmag_nT"]
    Tpar1, Tpar2 = b1["Tpar_eV"], b2["Tpar_eV"]
    Tperp1, Tperp2 = b1["Tperp_eV"], b2["Tperp_eV"]
    Te1, Te2 = b1["Te_eV"], b2["Te_eV"]

    dE_k = b2["Ek_exact"] - b1["Ek_exact"]
    dE_g = b2["Eg_exact"] - b1["Eg_exact"]
    dE_mech = dE_k + dE_g

    def log_mean(x1, x2):
        if abs(x2 - x1) / max(abs(x1), 1e-12) < 1e-6:
            return 0.5 * (x1 + x2)
        return (x2 - x1) / np.log(x2 / x1)

    Tpar_lm = log_mean(Tpar1, Tpar2)
    Tperp_lm = log_mean(Tperp1, Tperp2)
    Te_lm = log_mean(Te1, Te2)
    Tp_lm = log_mean(b1["Tp_eV"], b2["Tp_eV"])

    H_par_p = 0.5 * Tpar_lm * np.log((Tpar2 * B2**2 / n2**2) / (Tpar1 * B1**2 / n1**2))
    H_perp_p = 1.0 * Tperp_lm * np.log((Tperp2 / B2) / (Tperp1 / B1))
    H_tot_p = H_par_p + H_perp_p
    H_iso_p = 1.5 * (b2["Tp_eV"] - b1["Tp_eV"]) - Tp_lm * np.log(n2 / n1)
    H_e_req = 1.5 * (Te2 - Te1) - Te_lm * np.log(n2 / n1)

    W_Pe = -(Te2 - Te1) - Te_lm * np.log(n2 / n1)
    W_Pp_aniso = -(Tpar2 - Tpar1) - Tpar_lm * np.log(n2 / n1) + (Tpar_lm - Tperp_lm) * np.log(B2 / B1)
    W_Pp_iso = -(b2["Tp_eV"] - b1["Tp_eV"]) - Tp_lm * np.log(n2 / n1)

    pw_n1 = (b1["Pw_nPa"] * 1e-9) / (n1 * 1e6 * EV)
    pw_n2 = (b2["Pw_nPa"] * 1e-9) / (n2 * 1e6 * EV)
    pw_n_lm = log_mean(max(pw_n1, 1e-6), max(pw_n2, 1e-6))
    W_wave = -(pw_n2 - pw_n1) - pw_n_lm * np.log(n2 / n1)
    dE_wave_loss = b1["Ew2_dak"] - b2["Ew2_dak"]
    D_wave_heat = dE_wave_loss - W_wave

    W_mech_model = W_Pe + W_Pp_aniso + W_wave
    dE_mech_resid = dE_mech - W_mech_model

    # (1) Proton-only heating vs acceleration split
    E_supplied_p = dE_mech + H_tot_p
    frac_accel_p = dE_mech / E_supplied_p if abs(E_supplied_p) > 1e-6 else np.nan
    frac_heat_p = H_tot_p / E_supplied_p if abs(E_supplied_p) > 1e-6 else np.nan

    # (2) Combined proton + electron heat-supply vs acceleration split
    H_tot_pe = H_tot_p + H_e_req
    E_supplied_pe = dE_mech + H_tot_pe
    frac_accel_pe = dE_mech / E_supplied_pe if abs(E_supplied_pe) > 1e-6 else np.nan
    frac_heat_pe = H_tot_pe / E_supplied_pe if abs(E_supplied_pe) > 1e-6 else np.nan
    frac_hp_in_pe = H_tot_p / E_supplied_pe if abs(E_supplied_pe) > 1e-6 else np.nan
    frac_he_in_pe = H_e_req / E_supplied_pe if abs(E_supplied_pe) > 1e-6 else np.nan

    return {
        "r1_to_r2_Rs": [round(r1, 2), round(r2, 2)],
        "dE_k_eV": round(dE_k, 2),
        "dE_g_eV": round(dE_g, 2),
        "dE_mech_eV": round(dE_mech, 2),
        "W_Pe_ambipolar_eV": round(W_Pe, 2),
        "W_Pp_aniso_eV": round(W_Pp_aniso, 2),
        "W_Pp_iso_eV": round(W_Pp_iso, 2),
        "W_wave_eV": round(W_wave, 2),
        "W_mech_accounted_eV": round(W_mech_model, 2),
        "dE_mech_residual_eV": round(dE_mech_resid, 2),
        "H_par_p_eV": round(H_par_p, 2),
        "H_perp_p_eV": round(H_perp_p, 2),
        "H_tot_p_cgl_eV": round(H_tot_p, 2),
        "H_tot_p_iso_eV": round(H_iso_p, 2),
        "H_e_required_eV": round(H_e_req, 2),
        "H_tot_p_plus_e_eV": round(H_tot_pe, 2),
        "dE_wave_flux_loss_eV": round(dE_wave_loss, 2),
        "D_wave_dissipation_eV": round(D_wave_heat, 2),
        "wave_heat_to_proton_heat_ratio": round(D_wave_heat / H_tot_p, 3) if H_tot_p > 1.0 else None,
        "accel_fraction_proton_only": round(frac_accel_p, 4),
        "heat_fraction_proton_only": round(frac_heat_p, 4),
        "accel_fraction_p_plus_e": round(frac_accel_pe, 4),
        "heat_fraction_p_plus_e": round(frac_heat_pe, 4),
        "proton_heat_fraction_in_p_plus_e": round(frac_hp_in_pe, 4),
        "electron_heat_fraction_in_p_plus_e": round(frac_he_in_pe, 4),
    }


def main():
    eph_psp = load_ephemeris("psp")
    eph_solo = load_ephemeris("solo")

    print("1. Fitting live PSP SQTN electron temperature law across exact PSP_DAYS manifest...")
    Te_fit = fit_live_psp_sqtn_Te(eph_psp)
    print("   Live SQTN fit:", json.dumps(Te_fit, indent=2))

    # Curated 10 mapped PSP-SolO conjunction streams (2021-2024)
    # Including Rivera et al. (2025) measured PSP W_Qe and measured SolO SWA-PAS alpha properties
    # for E11_slow_HCS (Table 1 & 3) and E11_slow_alfvenic (Table 2 & Sec. 3.2).
    CONJUNCTIONS = [
        dict(
            id="E11_slow_HCS", regime="slow_non_alfvenic", is_benchmark=True,
            psp_days=["20220225"], psp_win=("2022-02-25 12:50", "2022-02-25 13:30"),
            so_days=["20220228"],  so_win=("2022-02-28 13:30", "2022-02-28 16:00"),
            override_Te_psp_eV=0.75e6 * KB / EV,
            gamma_e_nom=1.23,
            rivera_Wqe_psp_Wm2=1.54, rivera_Wqe_psp_sd_Wm2=0.51,
            rivera_WK_psp_Wm2=4.76,
            rivera_solo_alpha={"A_He": 0.020, "v_alpha_kms": 449.0, "T_alpha_eV": 0.65e6 * KB / EV},
        ),
        dict(
            id="E11_slow_alfvenic", regime="slow_alfvenic", is_benchmark=True,
            psp_days=["20220225"], psp_win=("2022-02-25 20:30", "2022-02-25 22:15"),
            so_days=["20220226"],  so_win=("2022-02-26 09:00", "2022-02-26 12:00"),
            override_Te_psp_eV=0.47e6 * KB / EV,
            gamma_e_nom=1.23,
            rivera_Wqe_psp_Wm2=0.01, rivera_Wqe_psp_sd_Wm2=0.01,
            rivera_WK_psp_Wm2=5.78,
            rivera_solo_alpha={"A_He": 0.016, "v_alpha_kms": 537.0, "T_alpha_eV": 1.10e6 * KB / EV},
        ),
        dict(
            id="E11_fast", regime="fast", is_benchmark=True,
            psp_days=["20220225"], psp_win=("2022-02-25 15:00", "2022-02-25 16:40"),
            so_days=["20220227"],  so_win=("2022-02-27 09:00", "2022-02-27 17:00"),
            override_Te_psp_eV=0.35e6 * KB / EV,
            gamma_e_nom=1.28,
            rivera_Wqe_psp_Wm2=None, rivera_Wqe_psp_sd_Wm2=None,
            rivera_WK_psp_Wm2=10.7,
            rivera_solo_alpha=None,
        ),
        dict(
            id="E9_very_slow", regime="slow_non_alfvenic", is_benchmark=False,
            psp_days=["20210811", "20210812"], psp_win=("2021-08-11 10:00", "2021-08-12 16:00"),
            so_days=["20210815", "20210816"],  so_win=("2021-08-15 10:00", "2021-08-16 04:00"),
            override_Te_psp_eV=None, gamma_e_nom=1.25,
            rivera_Wqe_psp_Wm2=None, rivera_Wqe_psp_sd_Wm2=None, rivera_WK_psp_Wm2=None, rivera_solo_alpha=None,
        ),
        dict(
            id="E10_fast", regime="fast", is_benchmark=False,
            psp_days=["20211119", "20211120"], psp_win=("2021-11-19 12:00", "2021-11-20 08:00"),
            so_days=["20211121"],              so_win=("2021-11-21 12:00", "2021-11-21 23:00"),
            override_Te_psp_eV=None, gamma_e_nom=1.28,
            rivera_Wqe_psp_Wm2=None, rivera_Wqe_psp_sd_Wm2=None, rivera_WK_psp_Wm2=None, rivera_solo_alpha=None,
        ),
        dict(
            id="E12_fast_interm", regime="fast", is_benchmark=False,
            psp_days=["20220530", "20220531"], psp_win=("2022-05-30 06:00", "2022-05-31 18:00"),
            so_days=["20220602"],              so_win=("2022-06-02 10:00", "2022-06-02 23:00"),
            override_Te_psp_eV=None, gamma_e_nom=1.28,
            rivera_Wqe_psp_Wm2=None, rivera_Wqe_psp_sd_Wm2=None, rivera_WK_psp_Wm2=None, rivera_solo_alpha=None,
        ),
        dict(
            id="E15_fast_alfvenic", regime="fast", is_benchmark=False,
            psp_days=["20230317", "20230318"], psp_win=("2023-03-17 21:30", "2023-03-18 04:00"),
            so_days=["20230319"],              so_win=("2023-03-19 00:00", "2023-03-19 20:00"),
            override_Te_psp_eV=None, gamma_e_nom=1.28,
            rivera_Wqe_psp_Wm2=None, rivera_Wqe_psp_sd_Wm2=None, rivera_WK_psp_Wm2=None, rivera_solo_alpha=None,
        ),
        dict(
            id="E17_slow", regime="slow_non_alfvenic", is_benchmark=False,
            psp_days=["20230928"],             psp_win=("2023-09-28 12:00", "2023-09-28 19:00"),
            so_days=["20230930", "20231001"],  so_win=("2023-09-30 12:00", "2023-10-01 04:00"),
            override_Te_psp_eV=None, gamma_e_nom=1.25,
            rivera_Wqe_psp_Wm2=None, rivera_Wqe_psp_sd_Wm2=None, rivera_WK_psp_Wm2=None, rivera_solo_alpha=None,
        ),
        dict(
            id="E19_slow", regime="slow_non_alfvenic", is_benchmark=False,
            psp_days=["20240331"],             psp_win=("2024-03-31 05:00", "2024-03-31 09:00"),
            so_days=["20240402"],              so_win=("2024-04-02 09:00", "2024-04-02 18:00"),
            override_Te_psp_eV=None, gamma_e_nom=1.25,
            rivera_Wqe_psp_Wm2=None, rivera_Wqe_psp_sd_Wm2=None, rivera_WK_psp_Wm2=None, rivera_solo_alpha=None,
        ),
        dict(
            id="E19_alfvenic_slow", regime="slow_alfvenic", is_benchmark=False,
            psp_days=["20240331"],             psp_win=("2024-03-31 11:00", "2024-03-31 17:00"),
            so_days=["20240401"],              so_win=("2024-04-01 10:00", "2024-04-01 20:00"),
            override_Te_psp_eV=None, gamma_e_nom=1.28,
            rivera_Wqe_psp_Wm2=None, rivera_Wqe_psp_sd_Wm2=None, rivera_WK_psp_Wm2=None, rivera_solo_alpha=None,
        ),
    ]

    FAST_RADIAL_SCANS = [
        dict(
            id="FRS_E10_slow_interm",
            in_days=["20211121"],  in_win=("2021-11-21 00:00", "2021-11-21 18:00"),
            out_days=["20211117"], out_win=("2021-11-17 06:00", "2021-11-17 22:00"),
        ),
        dict(
            id="FRS_E12_alfvenic_slow",
            in_days=["20220531"],  in_win=("2022-05-31 12:00", "2022-05-31 20:00"),
            out_days=["20220528", "20220529"], out_win=("2022-05-28 15:00", "2022-05-29 13:00"),
        ),
        dict(
            id="FRS_E15_slow",
            in_days=["20230317"],  in_win=("2023-03-17 06:00", "2023-03-17 18:00"),
            out_days=["20230315"], out_win=("2023-03-15 00:00", "2023-03-15 18:00"),
        ),
    ]

    psp_cache_1m, psp_cache_4, so_cache = {}, {}, {}
    def get_psp(ymd, use_mag4=False):
        c = psp_cache_4 if use_mag4 else psp_cache_1m
        if ymd not in c:
            c[ymd] = load_psp_day(ymd, use_mag4=use_mag4, eph=eph_psp)
        return c[ymd]

    def get_so(ymd):
        if ymd not in so_cache:
            so_cache[ymd] = load_solo_day(ymd, eph=eph_solo)
        return so_cache[ymd]

    print("\n2. Evaluating 10 PSP-SolO conjunction streams (with measured q_e tests, live alphas, and p+e heating split)...")
    conj_results = []
    cadence_conv = []

    for ev in CONJUNCTIONS:
        t0_p, t1_p = utc_ts(ev["psp_win"][0]), utc_ts(ev["psp_win"][1])
        t0_s, t1_s = utc_ts(ev["so_win"][0]), utc_ts(ev["so_win"][1])
        sp_1m = slice_days(ev["psp_days"], t0_p, t1_p, lambda y: get_psp(y, False))
        sp_4 = slice_days(ev["psp_days"], t0_p, t1_p, lambda y: get_psp(y, True))
        so = slice_days(ev["so_days"], t0_s, t1_s, get_so)
        if sp_1m is None or so is None:
            print(f"  [SKIP] {ev['id']}: missing data")
            continue

        sp = sp_4 if (sp_4 is not None and sp_4["mag_src"] == "mag4") else sp_1m
        ge = ev["gamma_e_nom"]
        if ev["override_Te_psp_eV"] is not None:
            Te_psp = np.full(len(sp["t"]), ev["override_Te_psp_eV"])
            te_psp_src = "Rivera+24/25_SPANe"
        else:
            valid_te = np.isfinite(sp["Te_eV"])
            if valid_te.mean() >= 0.25:
                Te_med = float(np.nanmedian(sp["Te_eV"]))
                Te_psp = np.where(valid_te, sp["Te_eV"], Te_med)
                te_psp_src = f"live_SQTN ({valid_te.mean()*100:.0f}%)"
            else:
                Te_psp = predict_Te_eV(sp["r_Rs"], sp["V_kms"][:, 0], Te_fit)
                te_psp_src = "live_SQTN_fit"

        n_psp_m = float(np.mean(sp["n_cm3"]))
        n_so_m = float(np.mean(so["n_cm3"]))
        Te_psp_m = float(np.mean(Te_psp))
        Te_so_nom = np.full(len(so["t"]), predict_Te_eV(
            so["r_Rs"], so["V_kms"][:, 0], Te_fit,
            anchor_Te_eV=Te_psp_m, anchor_n=n_psp_m, target_n=n_so_m, gamma_e=ge
        ))

        b_psp = compute_window_budget(sp["n_cm3"], sp["V_kms"], sp["B_nT"], sp["Tp_eV"],
                                      sp["Tpar_eV"], sp["Tperp_eV"], Te_psp, sp["r_Rs"], gamma_e=ge)
        b_so = compute_window_budget(so["n_cm3"], so["V_kms"], so["B_nT"], so["Tp_eV"],
                                     so["Tpar_eV"], so["Tperp_eV"], Te_so_nom, so["r_Rs"], gamma_e=ge)

        ci_psp = block_bootstrap_budget(sp, Te_psp, gamma_e=ge, n_boot=400, block_sec=600.0, seed=101)
        ci_so = block_bootstrap_budget(so, Te_so_nom, gamma_e=ge, n_boot=400, block_sec=1800.0, seed=202)

        # Sensitivity to gamma_e in [1.20, 1.33]
        ge_sens = {}
        for g_test in [1.20, 1.25, 1.28, 1.33]:
            Te_so_g = np.full(len(so["t"]), predict_Te_eV(
                so["r_Rs"], so["V_kms"][:, 0], Te_fit,
                anchor_Te_eV=Te_psp_m, anchor_n=n_psp_m, target_n=n_so_m, gamma_e=g_test
            ))
            bp_g = compute_window_budget(sp["n_cm3"], sp["V_kms"], sp["B_nT"], sp["Tp_eV"],
                                         sp["Tpar_eV"], sp["Tperp_eV"], Te_psp, sp["r_Rs"], gamma_e=g_test)
            bs_g = compute_window_budget(so["n_cm3"], so["V_kms"], so["B_nT"], so["Tp_eV"],
                                         so["Tpar_eV"], so["Tperp_eV"], Te_so_g, so["r_Rs"], gamma_e=g_test)
            ge_sens[f"gamma_e={g_test:.2f}"] = {
                "Etot_full_psp": round(bp_g["Etot_exact_full"], 1),
                "Etot_full_so": round(bs_g["Etot_exact_full"], 1),
                "rel_change_pct": round((bs_g["Etot_exact_full"] - bp_g["Etot_exact_full"]) / bp_g["Etot_exact_full"] * 100, 1),
            }

        # =====================================================================
        # POINT 1: TEST INFERRED ELECTRON HEAT FLUX AGAINST PSP MEASUREMENTS
        # =====================================================================
        # Compute electron beta_e at PSP
        beta_e_psp = b_psp["beta_p"] * (b_psp["Te_eV"] / max(b_psp["Tp_eV"], 0.1))
        eqe_hal23_psp, eqe_hal21_psp = empirical_halekas_qe_eV(
            b_psp["Etot_exact_no_qe"], b_psp["Te_eV"], b_psp["vR_kms"], b_psp["theta_BR_deg"], beta_e_psp
        )
        # Convert Rivera+25 measured W_Qe (W/m^2 scaled to R_sun) to eV per proton using this window's exact F_mass
        nvR_Rsun2_psp = float(np.mean(sp["n_cm3"] * 1e6 * sp["V_kms"][:, 0] * 1e3 * (sp["r_Rs"]**2)))
        if ev["rivera_Wqe_psp_Wm2"] is not None:
            eqe_meas_psp = float(ev["rivera_Wqe_psp_Wm2"] / (nvR_Rsun2_psp * EV))
            eqe_meas_psp_sd = float(ev["rivera_Wqe_psp_sd_Wm2"] / (nvR_Rsun2_psp * EV))
            eqe_meas_src = "Rivera+25_SPANe_direct"
        else:
            eqe_meas_psp = eqe_hal23_psp
            eqe_meas_psp_sd = round(0.30 * eqe_hal23_psp, 1)
            eqe_meas_src = "Halekas+23_Fig2_empirical"

        # Empirical radial decay factor for specific heat flux q_eR/(n v_R) ~ (r2/r1)^-(alpha_q - 2) * cos(theta_2)/cos(theta_1)
        cos_ratio = np.cos(np.deg2rad(b_so["theta_BR_deg"])) / max(np.cos(np.deg2rad(b_psp["theta_BR_deg"])), 0.1)
        r_ratio = b_so["r_Rs"] / b_psp["r_Rs"]
        eqe_so_flat = eqe_meas_psp
        eqe_so_r25 = eqe_meas_psp * (r_ratio ** -0.5) * cos_ratio
        eqe_so_r28 = eqe_meas_psp * (r_ratio ** -0.8) * cos_ratio

        def _rc(e1, e2):
            return round((e2 - e1) / e1 * 100.0, 1)

        E1_noqe, E2_noqe = b_psp["Etot_exact_no_qe"], b_so["Etot_exact_no_qe"]
        part = compute_heating_vs_acceleration(b_psp, b_so, gamma_e=ge)

        # Direct live SPAN-e L3 PAD diagnostic (first PSP day covering window)
        v_rel_med = np.nanmedian(sp["V_kms"] - sp["V_sc_kms"], axis=0)
        b_med = np.nanmedian(sp["B_nT"], axis=0)
        spe_pad_diag = compute_spe_pad_flux_diag(
            ev["psp_days"][0], t0_p, t1_p, v_rel_med, b_med,
            b_psp["n_cm3"], b_psp["vR_kms"], b_psp["r_Rs"], b_psp["Te_eV"]
        )

        # Implied local external electron heating H_e^ext = H_e^req - (-Delta E_qe)
        H_e_req = part["H_e_required_eV"]
        qe_test = {
            "source_psp": eqe_meas_src,
            "Eqe_thermo_Qext0_psp_eV": round(b_psp["Eqe_thermo"], 1),
            "Eqe_thermo_Qext0_so_eV": round(b_so["Eqe_thermo"], 1),
            "Eqe_thermo_over_Ek_psp": round(b_psp["Eqe_thermo"] / b_psp["Ek_exact"], 3),
            "Eqe_thermo_over_Etot_psp": round(b_psp["Eqe_thermo"] / b_psp["Etot_exact_full"], 4),
            "Eqe_meas_psp_eV": round(eqe_meas_psp, 1),
            "Eqe_meas_psp_sd_eV": round(eqe_meas_psp_sd, 1),
            "Eqe_meas_over_Ek_psp": round(eqe_meas_psp / b_psp["Ek_exact"], 3),
            "Eqe_hal23_emp_psp_eV": round(eqe_hal23_psp, 1),
            "Eqe_hal21_satreg_psp_eV": round(eqe_hal21_psp, 1),
            "Eqe_meas_so_flat_eV": round(eqe_so_flat, 1),
            "Eqe_meas_so_r25_eV": round(eqe_so_r25, 1),
            "Eqe_meas_so_r28_eV": round(eqe_so_r28, 1),
            "rel_change_pct_no_qe": _rc(E1_noqe, E2_noqe),
            "rel_change_pct_meas_flat": _rc(E1_noqe + eqe_meas_psp, E2_noqe + eqe_so_flat),
            "rel_change_pct_meas_decay_r25": _rc(E1_noqe + eqe_meas_psp, E2_noqe + eqe_so_r25),
            "rel_change_pct_meas_decay_r28": _rc(E1_noqe + eqe_meas_psp, E2_noqe + eqe_so_r28),
            "rel_change_pct_meas_solo_zero": _rc(E1_noqe + eqe_meas_psp, E2_noqe),
            "rel_change_pct_thermo_Qext0": _rc(b_psp["Etot_exact_full"], b_so["Etot_exact_full"]),
            "implied_He_ext_if_meas_flat_eV": round(H_e_req, 1),
            "implied_He_ext_if_meas_r25_eV": round(H_e_req - (eqe_meas_psp - eqe_so_r25), 1),
            "spe_pad_live_diag": spe_pad_diag,
        }

        # =====================================================================
        # POINT 2: EXACT MULTI-SPECIES (p + alpha + e) PER-AMU ENERGY BUDGET
        # =====================================================================
        alpha_info = None
        alpha_budget = None
        if "n_alpha_cm3" in sp and np.isfinite(sp["n_alpha_cm3"]).mean() > 0.2:
            oka = np.isfinite(sp["n_alpha_cm3"]) & np.isfinite(sp["V_alpha_kms"][:, 0]) & np.isfinite(sp["T_alpha_eV"])
            a_he_arr = np.clip(sp["n_alpha_cm3"] / np.maximum(sp["n_spi_cm3"], 1e-3), 0.0, 0.20)
            a_he_med = float(np.nanmedian(a_he_arr[oka]))
            v_a_psp = np.where(oka[:, None], sp["V_alpha_kms"], sp["V_kms"])
            T_a_psp = np.where(oka, sp["T_alpha_eV"], float(np.nanmedian(sp["T_alpha_eV"][oka])))
            Tpar_a_psp = np.where(oka & np.isfinite(sp["Tpar_alpha_eV"]), sp["Tpar_alpha_eV"], T_a_psp)
            Tperp_a_psp = np.where(oka & np.isfinite(sp["Tperp_alpha_eV"]), sp["Tperp_alpha_eV"], T_a_psp)
            a_he_use_psp = np.where(oka, a_he_arr, a_he_med)

            # On PSP, n_cm3 is electron density if SQTN present and >= n_spi
            n_is_e_psp = bool(sp["has_sqtn"] and np.isfinite(sp["n_qtn_cm3"]).mean() > 0.25)
            ap_psp = compute_multispecies_alpha_budget(
                sp["n_cm3"], sp["V_kms"], sp["B_nT"], sp["Tp_eV"], sp["Tpar_eV"], sp["Tperp_eV"],
                Te_psp, sp["r_Rs"], A_He=a_he_use_psp, Va_kms=v_a_psp, Ta_eV=T_a_psp,
                Tpar_a_eV=Tpar_a_psp, Tperp_a_eV=Tperp_a_psp,
                n_is_electron=n_is_e_psp, gamma_e=ge, Eqe_per_e_eV=eqe_meas_psp,
            )

            # SolO alphas: direct Rivera+25 measurement if available; else bracketed drift/zero-drift/equal-speed
            dv_ap_psp = ap_psp["dv_ap_kms"]
            # (a) Primary SolO alpha model: Rivera+25 direct if E11 slow/SASW, else Alfven-scaled drift along B
            if ev["rivera_solo_alpha"] is not None:
                ra = ev["rivera_solo_alpha"]
                a_he_so = ra["A_He"]
                dv_so = ra["v_alpha_kms"] - b_so["vR_kms"]
                Ta_so = ra["T_alpha_eV"]
                so_alpha_src = "Rivera+25_SolO_PAS_measured"
            else:
                a_he_so = a_he_med
                dv_so = max(0.0, dv_ap_psp * min(1.0, b_so["vA_kms"] / max(b_psp["vA_kms"], 1.0)))
                Ta_so = ap_psp["T_alpha_eV"] * (b_so["Tp_eV"] / max(b_psp["Tp_eV"], 0.1))
                so_alpha_src = "conserved_AHe_vA_scaled_drift"

            b_norm_so = np.linalg.norm(so["B_nT"], axis=1)
            bh_so = so["B_nT"] / np.maximum(b_norm_so[:, None], 1e-12)
            pol_so = np.sign(b_so["BR_nT"]) if b_so["BR_nT"] != 0 else 1.0
            Va_so_drift = so["V_kms"] + (pol_so * dv_so) * bh_so
            ap_so_nom = compute_multispecies_alpha_budget(
                so["n_cm3"], so["V_kms"], so["B_nT"], so["Tp_eV"], so["Tpar_eV"], so["Tperp_eV"],
                Te_so_nom, so["r_Rs"], A_He=a_he_so, Va_kms=Va_so_drift, Ta_eV=Ta_so,
                n_is_electron=False, gamma_e=ge, Eqe_per_e_eV=eqe_so_r25,
            )
            # (b) Zero-drift SolO bound (v_alpha = v_p at SolO -> max drift kinetic release)
            ap_so_zero = compute_multispecies_alpha_budget(
                so["n_cm3"], so["V_kms"], so["B_nT"], so["Tp_eV"], so["Tpar_eV"], so["Tperp_eV"],
                Te_so_nom, so["r_Rs"], A_He=a_he_so, Va_kms=so["V_kms"], Ta_eV=Ta_so,
                n_is_electron=False, gamma_e=ge, Eqe_per_e_eV=eqe_so_r25,
            )
            # (c) Equal-speed baseline at BOTH spacecraft (Dakeyo+26 App. B approximation)
            ap_psp_eq = compute_multispecies_alpha_budget(
                sp["n_cm3"], sp["V_kms"], sp["B_nT"], sp["Tp_eV"], sp["Tpar_eV"], sp["Tperp_eV"],
                Te_psp, sp["r_Rs"], A_He=a_he_use_psp, Va_kms=sp["V_kms"], Ta_eV=T_a_psp,
                Tpar_a_eV=Tpar_a_psp, Tperp_a_eV=Tperp_a_psp,
                n_is_electron=n_is_e_psp, gamma_e=ge, Eqe_per_e_eV=eqe_meas_psp,
            )

            alpha_info = {
                "A_He_med": round(a_he_med, 4),
                "v_alpha_kms": round(float(np.nanmedian(sp["V_alpha_kms"][oka, 0])), 1),
                "dv_ap_psp_kms": round(dv_ap_psp, 1),
                "T_alpha_eV": round(float(np.nanmedian(sp["T_alpha_eV"][oka])), 1),
                "alpha_mass_flux_frac_psp": round(ap_psp["alpha_mass_flux_frac"], 4),
            }
            alpha_budget = {
                "solo_alpha_source": so_alpha_src,
                "psp_amu": {k: round(v, 2) for k, v in ap_psp.items()},
                "solo_amu_nominal": {k: round(v, 2) for k, v in ap_so_nom.items()},
                "rel_change_no_qe_pct": _rc(ap_psp["Etot_alpha_no_qe_amu"], ap_so_nom["Etot_alpha_no_qe_amu"]),
                "rel_change_meas_r25_pct": _rc(ap_psp["Etot_alpha_meas_qe_amu"], ap_so_nom["Etot_alpha_meas_qe_amu"]),
                "rel_change_thermo_Qext0_pct": _rc(ap_psp["Etot_alpha_thermo_amu"], ap_so_nom["Etot_alpha_thermo_amu"]),
                "rel_change_no_qe_solo_zerodrift_pct": _rc(ap_psp["Etot_alpha_no_qe_amu"], ap_so_zero["Etot_alpha_no_qe_amu"]),
                "rel_change_no_qe_equal_speed_pct": _rc(ap_psp_eq["Etot_alpha_no_qe_amu"], ap_so_zero["Etot_alpha_no_qe_amu"]),
                "shift_vs_proton_only_no_qe_pp": round(
                    _rc(ap_psp["Etot_alpha_no_qe_amu"], ap_so_nom["Etot_alpha_no_qe_amu"]) - _rc(E1_noqe, E2_noqe), 2
                ),
                "shift_vs_proton_only_thermo_pp": round(
                    _rc(ap_psp["Etot_alpha_thermo_amu"], ap_so_nom["Etot_alpha_thermo_amu"])
                    - _rc(b_psp["Etot_exact_full"], b_so["Etot_exact_full"]), 2
                ),
            }

        # Surface-referenced gravity normalization check (Rivera et al. 2024/2025 convention: +GM/Rsun = +1990.5 eV)
        E_g_surf_offset = M_PE * GMSUN / (RSUN * EV)
        surf_grav_check = {
            "GM_over_Rsun_eV": round(E_g_surf_offset, 2),
            "rel_change_no_qe_surface_grav_pct": _rc(E1_noqe + E_g_surf_offset, E2_noqe + E_g_surf_offset),
            "rel_change_meas_flat_surface_grav_pct": _rc(
                E1_noqe + eqe_meas_psp + E_g_surf_offset, E2_noqe + eqe_so_flat + E_g_surf_offset
            ),
            "rel_change_thermo_surface_grav_pct": _rc(
                b_psp["Etot_exact_full"] + E_g_surf_offset, b_so["Etot_exact_full"] + E_g_surf_offset
            ),
        }

        f_mass = b_psp["Fmass_1au"] / b_so["Fmass_1au"]
        f_mag = abs(b_psp["FBR_1au"]) / max(abs(b_so["FBR_1au"]), 1e-6)
        pol_match = bool(np.sign(b_psp["BR_nT"]) == np.sign(b_so["BR_nT"]))

        his_info = None
        if "o7o6" in so and np.isfinite(so["o7o6"]).any():
            his_info = {
                "O7_O6_med": round(float(np.nanmedian(so["o7o6"])), 4),
                "Fe_O_med": round(float(np.nanmedian(so["feo"])), 4) if np.isfinite(so["feo"]).any() else None,
            }

        if sp_4 is not None and sp_4["mag_src"] == "mag4":
            b_psp_1m = compute_window_budget(
                sp_1m["n_cm3"], sp_1m["V_kms"], sp_1m["B_nT"], sp_1m["Tp_eV"],
                sp_1m["Tpar_eV"], sp_1m["Tperp_eV"],
                Te_psp[:len(sp_1m["t"])] if len(Te_psp) == len(sp_1m["t"]) else np.full(len(sp_1m["t"]), Te_psp_m),
                sp_1m["r_Rs"], gamma_e=ge,
            )
            cadence_conv.append({
                "id": ev["id"],
                "Ew2_1m": round(b_psp_1m["Ew2_dak"], 2),
                "Ew2_4cyc": round(b_psp["Ew2_dak"], 2),
                "ES_exact_1m": round(b_psp_1m["ES_exact"], 2),
                "ES_exact_4cyc": round(b_psp["ES_exact"], 2),
                "Etot_full_1m": round(b_psp_1m["Etot_exact_full"], 2),
                "Etot_full_4cyc": round(b_psp["Etot_exact_full"], 2),
                "sigma_c_1m": round(b_psp_1m["sigma_c"], 3),
                "sigma_c_4cyc": round(b_psp["sigma_c"], 3),
            })

        def rel_change_boot(key):
            v1, v2 = b_psp[key], b_so[key]
            s1, s2 = ci_psp[key]["sd"], ci_so[key]["sd"]
            rc = (v2 - v1) / v1 * 100.0
            sd_rc = abs(v2 / v1) * np.sqrt((s2 / max(abs(v2), 1e-6))**2 + (s1 / max(abs(v1), 1e-6))**2) * 100.0
            return round(rc, 1), round(sd_rc, 1)

        rc_dak, sd_dak = rel_change_boot("Etot_dak")
        rc_noqe, sd_noqe = rel_change_boot("Etot_exact_no_qe")
        rc_full, sd_full = rel_change_boot("Etot_exact_full")

        def sc_ss_pos(eph, t_mid, r_Rs, v_kms):
            lat = float(np.interp(t_mid, eph["t"], eph["lat"]))
            rad = np.deg2rad(eph["hgi_lon"])
            lon = float(np.rad2deg(np.arctan2(np.interp(t_mid, eph["t"], np.sin(rad)),
                                              np.interp(t_mid, eph["t"], np.cos(rad)))) % 360.0)
            dt_hr = ((r_Rs - 2.5) * (RSUN / 1e3) / max(v_kms, 100.0)) / 3600.0
            phi_ss = (lon + OMEGA_SID_DEG_HR * dt_hr - OMEGA_SID_DEG_HR * (t_mid / 3600.0)) % 360.0
            return lat, phi_ss

        lat_p, phi_ss_p = sc_ss_pos(eph_psp, float(np.mean(sp["t"])), b_psp["r_Rs"], b_psp["vR_kms"])
        lat_s, phi_ss_s = sc_ss_pos(eph_solo, float(np.mean(so["t"])), b_so["r_Rs"], b_so["vR_kms"])
        dlat_hgi = lat_s - lat_p
        dphi_ss = ((phi_ss_s - phi_ss_p + 180.0) % 360.0) - 180.0

        row = {
            "id": ev["id"],
            "regime": ev["regime"],
            "is_benchmark": ev["is_benchmark"],
            "psp_win": ev["psp_win"],
            "so_win": ev["so_win"],
            "mag_src_psp": sp["mag_src"],
            "te_psp_src": te_psp_src,
            "gamma_e_nom": ge,
            "dLat_HGI_deg": round(dlat_hgi, 2),
            "dPhi_ss_deg": round(dphi_ss, 2),
            "pol_match": pol_match,
            "f_mass": round(f_mass, 3),
            "f_mag": round(f_mag, 3),
            "f_mass_over_f_mag": round(f_mass / max(f_mag, 1e-6), 3),
            "his_composition": his_info,
            "psp_alpha": alpha_info,
            "alpha_multispecies_budget": alpha_budget,
            "electron_heat_flux_tests": qe_test,
            "surface_gravity_check": surf_grav_check,
            "psp": b_psp,
            "solo": b_so,
            "ci_psp": ci_psp,
            "ci_solo": ci_so,
            "rel_change_pct": {
                "dakeyo_ideal_no_qe": [rc_dak, sd_dak],
                "exact_cgl_no_qe": [rc_noqe, sd_noqe],
                "exact_cgl_meas_qe_flat": qe_test["rel_change_pct_meas_flat"],
                "exact_cgl_meas_qe_decay_r25": qe_test["rel_change_pct_meas_decay_r25"],
                "exact_cgl_with_thermo_qe_Qext0": [rc_full, sd_full],
            },
            "gamma_e_sensitivity": ge_sens,
            "heating_vs_accel": part,
        }
        conj_results.append(row)
        ab_str = (f"alpha_noqe:{alpha_budget['rel_change_no_qe_pct']:+5.1f}% "
                  f"(d={alpha_budget['shift_vs_proton_only_no_qe_pp']:+4.1f}pp)") if alpha_budget else "no_alpha"
        print(f"  {ev['id']:18s} | no_qe:{rc_noqe:+5.1f}±{sd_noqe:3.1f}% | meas_flat:{qe_test['rel_change_pct_meas_flat']:+5.1f}% | "
              f"meas_r25:{qe_test['rel_change_pct_meas_decay_r25']:+5.1f}% | Qext0:{rc_full:+5.1f}±{sd_full:3.1f}% | {ab_str} | "
              f"heat_p:{part['heat_fraction_proton_only']*100:4.1f}% / heat_p+e:{part['heat_fraction_p_plus_e']*100:4.1f}%")

    # Compute ensemble summaries across all 10 streams and strict-1D (N=7) subset
    def ens_stat(vals):
        a = np.asarray(vals, dtype=np.float64)
        return {
            "mean": round(float(np.mean(a)), 2),
            "se": round(float(np.std(a, ddof=1) / np.sqrt(len(a))), 2),
            "median": round(float(np.median(a)), 2),
            "min": round(float(np.min(a)), 2),
            "max": round(float(np.max(a)), 2),
        }

    strict = [r for r in conj_results if 0.80 <= r["f_mass_over_f_mag"] <= 1.25]
    ensemble = {}
    for lbl, grp in [("all_10", conj_results), ("strict_1d_N7", strict)]:
        ensemble[lbl] = {
            "n": len(grp),
            "dakeyo_ideal_no_qe_pct": ens_stat([r["rel_change_pct"]["dakeyo_ideal_no_qe"][0] for r in grp]),
            "exact_cgl_no_qe_pct": ens_stat([r["rel_change_pct"]["exact_cgl_no_qe"][0] for r in grp]),
            "exact_cgl_meas_qe_flat_pct": ens_stat([r["electron_heat_flux_tests"]["rel_change_pct_meas_flat"] for r in grp]),
            "exact_cgl_meas_qe_r25_pct": ens_stat([r["electron_heat_flux_tests"]["rel_change_pct_meas_decay_r25"] for r in grp]),
            "exact_cgl_thermo_Qext0_pct": ens_stat([r["rel_change_pct"]["exact_cgl_with_thermo_qe_Qext0"][0] for r in grp]),
            "alpha_no_qe_pct": ens_stat([r["alpha_multispecies_budget"]["rel_change_no_qe_pct"] for r in grp if r["alpha_multispecies_budget"]]),
            "alpha_meas_r25_pct": ens_stat([r["alpha_multispecies_budget"]["rel_change_meas_r25_pct"] for r in grp if r["alpha_multispecies_budget"]]),
            "alpha_thermo_Qext0_pct": ens_stat([r["alpha_multispecies_budget"]["rel_change_thermo_Qext0_pct"] for r in grp if r["alpha_multispecies_budget"]]),
            "alpha_shift_no_qe_pp": ens_stat([r["alpha_multispecies_budget"]["shift_vs_proton_only_no_qe_pp"] for r in grp if r["alpha_multispecies_budget"]]),
            "heat_frac_proton_only_pct": ens_stat([r["heating_vs_accel"]["heat_fraction_proton_only"] * 100.0 for r in grp]),
            "heat_frac_p_plus_e_pct": ens_stat([r["heating_vs_accel"]["heat_fraction_p_plus_e"] * 100.0 for r in grp]),
        }
    print("\n=== ENSEMBLE SUMMARIES ===")
    print(json.dumps(ensemble, indent=2))

    # 3. PSP-only Fast Radial Scans
    print("\n3. Evaluating PSP-only Fast Radial Scans (direct live SQTN Te at BOTH radii)...")
    frs_results = []
    for ev in FAST_RADIAL_SCANS:
        s1 = slice_days(ev["in_days"], utc_ts(ev["in_win"][0]), utc_ts(ev["in_win"][1]), lambda y: get_psp(y, False))
        s2 = slice_days(ev["out_days"], utc_ts(ev["out_win"][0]), utc_ts(ev["out_win"][1]), lambda y: get_psp(y, False))
        if s1 is None or s2 is None:
            continue
        ok1, ok2 = np.isfinite(s1["Te_eV"]), np.isfinite(s2["Te_eV"])
        if ok1.sum() < 20 or ok2.sum() < 20:
            continue
        Te1 = np.where(ok1, s1["Te_eV"], np.nanmedian(s1["Te_eV"]))
        Te2 = np.where(ok2, s2["Te_eV"], np.nanmedian(s2["Te_eV"]))
        ge_meas = float(1.0 + np.log(np.mean(Te2) / np.mean(Te1)) / np.log(np.mean(s2["n_cm3"]) / np.mean(s1["n_cm3"])))
        ge_use = float(np.clip(ge_meas, 1.12, 1.55))
        b1 = compute_window_budget(s1["n_cm3"], s1["V_kms"], s1["B_nT"], s1["Tp_eV"],
                                   s1["Tpar_eV"], s1["Tperp_eV"], Te1, s1["r_Rs"], gamma_e=ge_use)
        b2 = compute_window_budget(s2["n_cm3"], s2["V_kms"], s2["B_nT"], s2["Tp_eV"],
                                   s2["Tpar_eV"], s2["Tperp_eV"], Te2, s2["r_Rs"], gamma_e=ge_use)
        ci1 = block_bootstrap_budget(s1, Te1, gamma_e=ge_use, n_boot=400, block_sec=600.0, seed=301)
        ci2 = block_bootstrap_budget(s2, Te2, gamma_e=ge_use, n_boot=400, block_sec=600.0, seed=302)
        part = compute_heating_vs_acceleration(b1, b2, gamma_e=ge_use)
        rc_dak = (b2["Etot_dak"] - b1["Etot_dak"]) / b1["Etot_dak"] * 100.0
        rc_noqe = (b2["Etot_exact_no_qe"] - b1["Etot_exact_no_qe"]) / b1["Etot_exact_no_qe"] * 100.0
        rc_full = (b2["Etot_exact_full"] - b1["Etot_exact_full"]) / b1["Etot_exact_full"] * 100.0
        frs_results.append({
            "id": ev["id"],
            "gamma_e_measured_direct": round(ge_meas, 3),
            "pol_match": bool(np.sign(b1["BR_nT"]) == np.sign(b2["BR_nT"])),
            "f_mass": round(b1["Fmass_1au"] / b2["Fmass_1au"], 3),
            "f_mag": round(abs(b1["FBR_1au"]) / max(abs(b2["FBR_1au"]), 1e-6), 3),
            "inner": b1, "outer": b2, "ci_inner": ci1, "ci_outer": ci2,
            "rel_change_pct": {
                "dakeyo_no_qe": round(rc_dak, 1),
                "exact_cgl_no_qe": round(rc_noqe, 1),
                "exact_cgl_thermo_Qext0": round(rc_full, 1),
            },
            "heating_vs_accel": part,
        })
        print(f"  {ev['id']:22s} | r={b1['r_Rs']:4.1f}->{b2['r_Rs']:4.1f} Rs | ge_meas={ge_meas:.2f} | "
              f"no_qe:{rc_noqe:+5.1f}% | Qext0:{rc_full:+5.1f}%")

    out = {
        "live_sqtn_Te_fit": Te_fit,
        "ensemble_summaries": ensemble,
        "conjunctions": conj_results,
        "fast_radial_scans": frs_results,
        "cadence_convergence_psp_mag4_vs_1m": cadence_conv,
    }
    out_path = os.path.join(SCRIPT_DIR, "conjunction_budget_results.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {out_path}")


if __name__ == "__main__":
    main()
