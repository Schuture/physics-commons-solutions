#!/usr/bin/env python3
"""
Master analysis, thermodynamic integration, exact identity verification,
like-for-like constant-pressure vs constant-volume chi-square tests,
IPL12 pressure-scaling control (fixed-rc and scaled-rc), equilibration audit
(tau_alpha, PT swap acceptance, aging drift, hot-vs-anneal independent starts,
Q6 amorphousness, FDT), 4-term elasticity decomposition, elasticity-definition
sensitivity (G_IS vs G_SF vs G_pl_acf vs G_fluct), and spectral soft-mode audit
for PC-004134 ("Microscopic relation between plateau shear elasticity and loss
of configurational entropy").
"""
import json
import os
import sys
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.stats import chi2 as chi2_dist


GAMMA_MAP = {
    "IPL6": 2.0, "IPL12": 4.0, "IPL18": 6.0,
    "KA_LJ": 5.16, "KA_WCA": 5.16, "WAHN": 5.0,
}
RHO0_MAP = {
    "IPL6": 1.00, "IPL12": 1.20, "IPL18": 1.20,
    "KA_LJ": 1.20, "KA_WCA": 1.20, "WAHN": 0.75,
}


def load_csv(path):
    return pd.read_csv(path, comment="#")


def interp_ti_ref(ti_df, rho_target):
    rhos = ti_df["rho"].values
    if rho_target < rhos[0] - 1e-4 or rho_target > rhos[-1] + 1e-4:
        raise ValueError(f"rho_target={rho_target:.5f} outside TI grid [{rhos[0]:.5f}, {rhos[-1]:.5f}]")
    rho_c = np.clip(rho_target, rhos[0], rhos[-1])
    s_ex = float(PchipInterpolator(rhos, ti_df["s_ex"].values)(rho_c))
    epot = float(PchipInterpolator(rhos, ti_df["epot"].values)(rho_c))
    d_rho = np.diff(np.concatenate([[0.0], rhos]))
    z_err = ti_df["Z_err"].values
    s_err = float(np.sqrt(np.sum((z_err / np.maximum(rhos, 1e-3) * d_rho) ** 2)))
    return dict(s_ex=s_ex, epot=epot, s_err=s_err)


def _pchip_s_tot_curve(T, s_id, y, s_tot_top, ens):
    b = 1.0 / T
    cs = PchipInterpolator(b[::-1], y[::-1])
    s_tot = np.zeros_like(T)
    for k in range(len(T)):
        I = cs.integrate(b[-1], b[k]) if k < len(T) - 1 else 0.0
        if ens == "NVT":
            s_ex_k = (s_tot_top - s_id[-1]) + b[k] * y[k] - b[-1] * y[-1] - I
            s_tot[k] = s_id[k] + s_ex_k
        else:
            s_tot[k] = s_tot_top + b[k] * y[k] - b[-1] * y[-1] - I
    return s_tot


def integrate_entropy_pchip(
    df_in, ti_df, ens, P_target=0.0, anchor_df=None, N_part=256,
    T_anh_cut=None, ipl_n_ref=None, T_ti_ref=None,
    nvt_anh_fit=None, model_key=None
):
    """
    Compute exact s_tot(T), s_c_harm(T), and state-function-consistent s_c(T)
    along NVT or NPT path via PCHIP integration by parts over beta = 1/T.
    """
    df = df_in.sort_values("T").reset_index(drop=True).copy()
    df = df[df["rho"] > 0.3].reset_index(drop=True)
    T = df["T"].values
    b = 1.0 / T
    rho = df["rho"].values
    ep = df["epot"].values
    ht = df["htot"].values

    if anchor_df is not None:
        adf = anchor_df.sort_values("T").reset_index(drop=True)
        Ta = adf["T"].values
        ba = 1.0 / Ta
        epa = adf["epot"].values
        ref_top = interp_ti_ref(ti_df, adf["rho"].values[-1])
        cs_a = PchipInterpolator(ba[::-1], epa[::-1])
        I_a = cs_a.integrate(ba[-1], ba[0])
        s_ex_anchor = ref_top["s_ex"] + ba[0] * epa[0] - ba[-1] * epa[-1] - I_a
        s_tot_top = adf["s_id"].values[0] + s_ex_anchor
        epa_err = adf["epot_err"].values
        s_err_top = float(np.sqrt(ref_top["s_err"] ** 2 + (ba[0] * epa_err[0]) ** 2 + (0.5 * (ba[0] - ba[-1]) * np.mean(epa_err)) ** 2 / len(Ta)))
        assert abs(Ta[0] - T[-1]) / T[-1] < 1.5e-2, f"Anchor T={Ta[0]} != top liquid T={T[-1]}"
    else:
        rho_lookup = rho[-1]
        if ipl_n_ref is not None and T_ti_ref is not None:
            rho_lookup = rho[-1] * ((T_ti_ref / T[-1]) ** (3.0 / ipl_n_ref))
        ref = interp_ti_ref(ti_df, rho_lookup)
        s_ex_top = ref["s_ex"]
        s_tot_top = df["s_id"].values[-1] + s_ex_top
        s_err_top = ref["s_err"]

    y = ep if ens == "NVT" else ht
    y_err = df["epot_err"].values if ens == "NVT" else df["htot_err"].values
    s_tot = _pchip_s_tot_curve(T, df["s_id"].values, y, s_tot_top, ens)

    s_tot_err = np.zeros_like(T)
    for k in range(len(T)):
        db_tot = b[k] - b[-1]
        s_tot_err[k] = np.sqrt(
            s_err_top ** 2
            + (b[k] * y_err[k]) ** 2
            + (0.5 * db_tot * np.mean(y_err[k:])) ** 2 / max(1, len(T) - k)
        )

    df["s_tot"] = s_tot
    df["s_tot_err"] = s_tot_err
    df["s_ex"] = s_tot - df["s_id"].values
    df["s_c_harm"] = s_tot - df["s_harm"].values
    df["s_c_harm_err"] = np.sqrt(s_tot_err ** 2 + df["s_harm_err"].values ** 2)

    e_anh_eq = ep - df["e_IS"].values - 1.5 * (1.0 - 1.0 / N_part) * T
    df["e_anh_eq"] = e_anh_eq

    if ens == "NVT":
        if T_anh_cut is None:
            T_anh_cut = T[min(len(T) - 1, max(3, len(T) // 2 + 1))]
        mask = T <= T_anh_cut + 1e-9
        if np.sum(mask) >= 3:
            A = np.vstack([T[mask] ** 2, T[mask] ** 3]).T
            c2, c3 = np.linalg.lstsq(A, e_anh_eq[mask], rcond=None)[0]
        else:
            c2 = float(np.mean(e_anh_eq[mask] / (T[mask] ** 2)))
            c3 = 0.0
        df["s_anh"] = 2.0 * c2 * T + 1.5 * c3 * T ** 2
        df["e_anh_fit"] = c2 * T ** 2 + c3 * T ** 3
        anh_info = dict(mode="NVT_SKT", c2=float(c2), c3=float(c3))
    elif P_target > 0.0 and nvt_anh_fit is not None and model_key in GAMMA_MAP:
        c2, c3 = nvt_anh_fit["c2"], nvt_anh_fit["c3"]
        gam = GAMMA_MAP[model_key]
        r0 = RHO0_MAP[model_key]
        T_iso = T * ((r0 / rho) ** gam)
        df["T_iso"] = T_iso
        df["s_anh"] = 2.0 * c2 * T_iso + 1.5 * c3 * T_iso ** 2
        df["e_anh_fit"] = ((rho / r0) ** gam) * (c2 * T_iso ** 2 + c3 * T_iso ** 3)
        mode = "IPL_exact_scaling" if model_key.startswith("IPL") else "Roskilde_isomorph_NVT"
        anh_info = dict(mode=mode, gamma=gam, rho0=r0, c2=float(c2), c3=float(c3))
    else:
        df["s_anh"] = 0.0
        df["e_anh_fit"] = df["e_anh_eq"].values
        anh_info = dict(mode="harm_only_P0", c2=0.0, c3=0.0)

    df["s_c"] = df["s_c_harm"].values - df["s_anh"].values
    df["s_c_err"] = np.sqrt(df["s_c_harm_err"].values ** 2 + (0.25 * np.abs(df["s_anh"].values)) ** 2)
    df["h_IS"] = df["e_IS"].values + (P_target * df["v"].values if ens == "NPT" else 0.0)
    df["dG_th"] = df["G_IS"].values - df["G_pl"].values

    ti_meta = dict(s_tot_top=float(s_tot_top), s_err_top=float(s_err_top), ens=ens)
    return df, anh_info, ti_meta


def fit_slope_at_mid(x, y, yerr=None):
    if yerr is not None and np.all(yerr > 0):
        w = 1.0 / np.maximum(yerr, 1e-6) ** 2
    else:
        w = np.ones_like(x)
    W = np.sum(w)
    xm = np.sum(w * x) / W
    ym = np.sum(w * y) / W
    slope = np.sum(w * (x - xm) * (y - ym)) / np.sum(w * (x - xm) ** 2)
    val_mid = ym + slope * (np.mean(x) - xm)
    return float(slope), float(val_mid)


def window_summary(df, T_lo, T_hi, ens, P_target=0.0, ti_meta=None, n_boot=500, seed=42):
    """
    Compute equilibrium slopes, dimensionless coupling ratios (for BOTH exact
    s_c_harm and state-function-consistent s_c), 4-term elasticity decomposition,
    elasticity-definition sensitivity (G_IS vs G_SF vs G_pl_acf vs G_fluct),
    and complete equilibration diagnostics over [T_lo, T_hi].
    Uses correlated-TI PCHIP re-integration inside the Monte Carlo bootstrap.
    """
    idx_win = (df["T"].values >= T_lo - 1e-6) & (df["T"].values <= T_hi + 1e-6)
    sub = df[idx_win].copy().reset_index(drop=True)
    if len(sub) < 3:
        raise ValueError(f"Window [{T_lo}, {T_hi}] has only {len(sub)} points!")
    T = sub["T"].values
    lnT = np.log(T)
    T_mid = float(np.sqrt(T[0] * T[-1]))
    rho_mid = float(np.interp(T_mid, T, sub["rho"].values))

    ok_is = (sub["G_IS"].values > 0.0) & (sub["G_IS_err"].values <= 0.5 * sub["G_IS"].values)
    masked_T = [float(t) for t in T[~ok_is]]
    if np.sum(ok_is) < 3:
        raise ValueError(f"Window [{T_lo}, {T_hi}] has <3 valid G_IS points after masking {masked_T}")

    dsc_dT, sc_mid = fit_slope_at_mid(T, sub["s_c"].values, sub["s_c_err"].values)
    dsch_dT, sch_mid = fit_slope_at_mid(T, sub["s_c_harm"].values, sub["s_c_harm_err"].values)
    deIS_dT, _ = fit_slope_at_mid(T, sub["e_IS"].values, sub["e_IS_err"].values)
    dhIS_dT, _ = fit_slope_at_mid(T, sub["h_IS"].values, sub["e_IS_err"].values)
    drho_dT, _ = fit_slope_at_mid(T, sub["rho"].values)
    dlnw_dT, _ = fit_slope_at_mid(T, sub["mean_ln_w"].values, sub["mean_ln_w_err"].values)
    deanh_eq_dT, _ = fit_slope_at_mid(T, sub["e_anh_eq"].values)
    dsanh_dT, _ = fit_slope_at_mid(T, sub["s_anh"].values)

    dGpl_dT, Gpl_mid = fit_slope_at_mid(T, sub["G_pl"].values, sub["G_pl_err"].values)
    dGIS_dT, GIS_mid = fit_slope_at_mid(T[ok_is], sub["G_IS"].values[ok_is], sub["G_IS_err"].values[ok_is])
    dGB_dT, GB_mid = fit_slope_at_mid(T[ok_is], sub["G_born_IS"].values[ok_is], sub["G_born_IS_err"].values[ok_is])
    dGNA_dT, GNA_mid = fit_slope_at_mid(T[ok_is], sub["G_NA_IS"].values[ok_is], sub["G_NA_IS_err"].values[ok_is])
    ddGth_dT = dGIS_dT - dGpl_dT

    dlnGpl_dlnT, _ = fit_slope_at_mid(
        lnT, np.log(np.maximum(sub["G_pl"].values, 1e-6)),
        sub["G_pl_err"].values / np.maximum(sub["G_pl"].values, 1e-6),
    )
    dlnGIS_dlnT, _ = fit_slope_at_mid(
        lnT[ok_is], np.log(sub["G_IS"].values[ok_is]),
        sub["G_IS_err"].values[ok_is] / sub["G_IS"].values[ok_is],
    )
    dlnsc_dlnT, _ = fit_slope_at_mid(
        lnT, np.log(np.maximum(sub["s_c"].values, 1e-6)),
        sub["s_c_err"].values / np.maximum(sub["s_c"].values, 1e-6),
    )
    dlnsch_dlnT, _ = fit_slope_at_mid(
        lnT, np.log(np.maximum(sub["s_c_harm"].values, 1e-6)),
        sub["s_c_harm_err"].values / np.maximum(sub["s_c_harm"].values, 1e-6),
    )

    ok_acf = (sub["G_pl_acf"].values > 0.3) & (sub["G_pl_acf_err"].values < sub["G_pl_acf"].values)
    if np.sum(ok_acf) >= 3:
        dlnGacf_dlnT, _ = fit_slope_at_mid(
            lnT[ok_acf], np.log(sub["G_pl_acf"].values[ok_acf]),
            sub["G_pl_acf_err"].values[ok_acf] / sub["G_pl_acf"].values[ok_acf],
        )
        dGacf_dT, _ = fit_slope_at_mid(T[ok_acf], sub["G_pl_acf"].values[ok_acf], sub["G_pl_acf_err"].values[ok_acf])
    else:
        dlnGacf_dlnT, dGacf_dT = np.nan, np.nan

    ok_fl = sub["G_fluct"].values > 0.5
    if np.sum(ok_fl) >= 3:
        dlnGfl_dlnT, _ = fit_slope_at_mid(lnT[ok_fl], np.log(sub["G_fluct"].values[ok_fl]))
        dGfl_dT, _ = fit_slope_at_mid(T[ok_fl], sub["G_fluct"].values[ok_fl])
    else:
        dlnGfl_dlnT, dGfl_dT = np.nan, np.nan

    c_c = T_mid * dsc_dT
    c_c_harm = T_mid * dsch_dT
    c_c_pel_harm = dhIS_dT + T_mid * dlnw_dT + deanh_eq_dT
    c_c_pel_full = c_c_pel_harm - T_mid * dsanh_dT
    alphaP = -drho_dT / rho_mid

    # Correlated-TI Monte Carlo bootstrap (re-integrates PCHIP on perturbed y, TI anchor, s_harm, s_anh, G)
    rng = np.random.default_rng(seed)
    T_all = df["T"].values
    s_id_all = df["s_id"].values
    y_col = "epot" if ens == "NVT" else "htot"
    y_all = df[y_col].values
    y_err_all = df[y_col + "_err"].values
    s_harm_win = sub["s_harm"].values
    s_harm_err_win = sub["s_harm_err"].values
    s_anh_win = sub["s_anh"].values
    use_corr_ti = (ti_meta is not None)

    b_Rln_IS, b_Rln_IS_h, b_Rln_pl, b_Rln_pl_h = [], [], [], []
    b_KG_IS, b_KG_IS_h, b_KG_pl, b_KG_pl_h = [], [], [], []
    b_cc, b_cch, b_dGpl, b_dGIS, b_deIS = [], [], [], [], []
    for _ in range(n_boot):
        if use_corr_ti:
            s_top_b = ti_meta["s_tot_top"] + rng.normal(0.0, ti_meta["s_err_top"])
            y_b = y_all + rng.normal(0.0, y_err_all)
            s_tot_b = _pchip_s_tot_curve(T_all, s_id_all, y_b, s_top_b, ens)[idx_win]
            sch_b = s_tot_b - (s_harm_win + rng.normal(0.0, s_harm_err_win))
            anh_scale = 1.0 + rng.normal(0.0, 0.25)
            sc_b = sch_b - anh_scale * s_anh_win
        else:
            sc_b = sub["s_c"].values + rng.normal(0, sub["s_c_err"].values)
            sch_b = sub["s_c_harm"].values + rng.normal(0, sub["s_c_harm_err"].values)

        Gpl_b = sub["G_pl"].values + rng.normal(0, np.maximum(sub["G_pl_err"].values, 0.02 * sub["G_pl"].values))
        GIS_b = sub["G_IS"].values[ok_is] + rng.normal(
            0, np.maximum(sub["G_IS_err"].values[ok_is], 0.01 * sub["G_IS"].values[ok_is])
        )
        eIS_b = sub["e_IS"].values + rng.normal(0, sub["e_IS_err"].values)
        if np.any(sc_b <= 0.02) or np.any(sch_b <= 0.02) or np.any(Gpl_b <= 0.1) or np.any(GIS_b <= 0.1):
            continue
        s1, _ = fit_slope_at_mid(T, sc_b, sub["s_c_err"].values)
        sh1, _ = fit_slope_at_mid(T, sch_b, sub["s_c_harm_err"].values)
        g1, _ = fit_slope_at_mid(T, Gpl_b, sub["G_pl_err"].values)
        gi1, _ = fit_slope_at_mid(T[ok_is], GIS_b, sub["G_IS_err"].values[ok_is])
        ei1, _ = fit_slope_at_mid(T, eIS_b, sub["e_IS_err"].values)
        lg1, _ = fit_slope_at_mid(lnT, np.log(Gpl_b), sub["G_pl_err"].values / sub["G_pl"].values)
        lgi1, _ = fit_slope_at_mid(lnT[ok_is], np.log(GIS_b), sub["G_IS_err"].values[ok_is] / sub["G_IS"].values[ok_is])
        ls1, _ = fit_slope_at_mid(lnT, np.log(sc_b), sub["s_c_err"].values / sub["s_c"].values)
        lsh1, _ = fit_slope_at_mid(lnT, np.log(sch_b), sub["s_c_harm_err"].values / sub["s_c_harm"].values)
        b_dGpl.append(g1)
        b_dGIS.append(gi1)
        b_deIS.append(ei1)
        if ls1 > 0.05 and s1 > 0.03:
            b_Rln_IS.append(-lgi1 / ls1)
            b_Rln_pl.append(-lg1 / ls1)
            b_KG_IS.append(-gi1 / (rho_mid * T_mid * s1))
            b_KG_pl.append(-g1 / (rho_mid * T_mid * s1))
            b_cc.append(T_mid * s1)
        if lsh1 > 0.05 and sh1 > 0.03:
            b_Rln_IS_h.append(-lgi1 / lsh1)
            b_Rln_pl_h.append(-lg1 / lsh1)
            b_KG_IS_h.append(-gi1 / (rho_mid * T_mid * sh1))
            b_KG_pl_h.append(-g1 / (rho_mid * T_mid * sh1))
            b_cch.append(T_mid * sh1)

    # Equilibration, PT swap, FDT, aging, independent-start, and Q6 diagnostics
    dydT_all = np.gradient(df[y_col].values, df["T"].values)
    c_num_ref = dydT_all[idx_win] + (1.5 if ens == "NVT" else 0.0)
    fdt_ratio = float(np.mean(sub["c_fluct"].values) / np.mean(c_num_ref))

    # Internal window PT swap acceptance (pairs 0..len-2 connecting all window replicas)
    sw_vals = sub["swap_acc_up"].values[:-1] if len(sub) > 1 else sub["swap_acc_up"].values
    swap_min = float(np.min(sw_vals)) if len(sw_vals) > 0 else 0.0
    swap_max = float(np.max(sw_vals)) if len(sw_vals) > 0 else 0.0
    swap_med = float(np.median(sw_vals)) if len(sw_vals) > 0 else 0.0

    taus = sub["tau_alpha"].values
    n_tau_pos = int(np.sum(taus > 0))
    tau_min = float(np.min(taus[taus > 0])) if n_tau_pos > 0 else 0.0
    tau_max = float(np.max(taus)) if n_tau_pos > 0 else 0.0

    t_eq = float(sub["t_equil_lj"].iloc[0]) if "t_equil_lj" in sub.columns else np.nan
    t_pr = float(sub["t_prod_lj"].iloc[0]) if "t_prod_lj" in sub.columns else np.nan
    min_teq_over_tau = float(t_eq / tau_max) if (np.isfinite(t_eq) and tau_max > 0) else np.nan
    min_tprod_over_tau = float(t_pr / tau_max) if (np.isfinite(t_pr) and tau_max > 0) else np.nan
    q6_max = float(sub["Q6_IS"].max()) if "Q6_IS" in sub.columns else np.nan

    # Hot-vs-anneal independent-start z-scores (RMS and max across window points)
    indep = {}
    for tag, err_col in [("epot", "epot_se_indep"), ("rho", "rho_se_indep"), ("eIS", "eIS_se_indep"), ("GIS", "GIS_se_indep"), ("sharm", "sharm_se_indep")]:
        if f"{tag}_hot" in sub.columns and f"{tag}_ann" in sub.columns and err_col in sub.columns:
            diff = np.abs(sub[f"{tag}_hot"].values - sub[f"{tag}_ann"].values)
            se = np.maximum(sub[err_col].values, 1e-9)
            if tag == "rho" and ens == "NVT":
                z = np.zeros_like(diff)
            else:
                z = diff / se
            indep[f"z_rms_{tag}"] = float(np.sqrt(np.mean(z ** 2)))
            indep[f"z_max_{tag}"] = float(np.max(z))

    # First-half vs second-half aging drift z-scores
    aging = {}
    for col_h, err_c in [("epot", "epot_err"), ("rho", "rho_err"), ("eIS", "e_IS_err"), ("GIS", "G_IS_err")]:
        if f"{col_h}_h1" in sub.columns and f"{col_h}_h2" in sub.columns:
            if col_h == "rho" and ens == "NVT":
                z = np.zeros(len(sub))
            else:
                # SE of (h2 - h1) is ~2 * SE_full
                z = np.abs(sub[f"{col_h}_h2"].values - sub[f"{col_h}_h1"].values) / np.maximum(2.0 * sub[err_c].values, 1e-9)
            aging[f"z_rms_{col_h}"] = float(np.sqrt(np.mean(z ** 2)))
            aging[f"z_max_{col_h}"] = float(np.max(z))

    def _safe_ratio(num, den):
        return float(num / den) if (np.isfinite(num) and abs(den) > 1e-6) else float("nan")

    return dict(
        n_pts=len(sub), n_pts_IS=int(np.sum(ok_is)), masked_GIS_T=masked_T,
        T_lo=float(T[0]), T_hi=float(T[-1]), T_mid=T_mid, rho_mid=rho_mid,
        s_c_mid=sc_mid, s_c_harm_mid=sch_mid,
        G_born_mid=GB_mid, G_NA_mid=GNA_mid, G_IS_mid=GIS_mid, G_pl_mid=Gpl_mid,
        c_c=float(c_c), c_c_err=float(np.std(b_cc)) if b_cc else 0.0,
        c_c_harm=float(c_c_harm), c_c_harm_err=float(np.std(b_cch)) if b_cch else 0.0,
        c_c_pel_harm=float(c_c_pel_harm), c_c_pel_full=float(c_c_pel_full),
        deIS_dT=float(deIS_dT), deIS_dT_err=float(np.std(b_deIS)) if b_deIS else 0.0,
        dhIS_dT=float(dhIS_dT),
        T_dlnw_dT=float(T_mid * dlnw_dT),
        alphaP=float(alphaP), alphaP_T=float(alphaP * T_mid),
        dGB_dT=float(dGB_dT), neg_dGNA_dT=float(-dGNA_dT),
        dGIS_dT=float(dGIS_dT), dGIS_dT_err=float(np.std(b_dGIS)) if b_dGIS else 0.0,
        neg_ddGth_dT=float(-ddGth_dT),
        dGpl_dT=float(dGpl_dT), dGpl_dT_err=float(np.std(b_dGpl)) if b_dGpl else 0.0,
        dlnGpl_dlnT=float(dlnGpl_dlnT), dlnGIS_dlnT=float(dlnGIS_dlnT),
        dlnGacf_dlnT=float(dlnGacf_dlnT) if np.isfinite(dlnGacf_dlnT) else None,
        dlnGfl_dlnT=float(dlnGfl_dlnT) if np.isfinite(dlnGfl_dlnT) else None,
        dlnsc_dlnT=float(dlnsc_dlnT), dlnsch_dlnT=float(dlnsch_dlnT),
        R_ln_IS=float(-dlnGIS_dlnT / dlnsc_dlnT), R_ln_IS_err=float(np.std(b_Rln_IS)) if b_Rln_IS else 0.0,
        R_ln_IS_harm=float(-dlnGIS_dlnT / dlnsch_dlnT), R_ln_IS_harm_err=float(np.std(b_Rln_IS_h)) if b_Rln_IS_h else 0.0,
        K_G_IS=float(-dGIS_dT / (rho_mid * c_c)), K_G_IS_err=float(np.std(b_KG_IS)) if b_KG_IS else 0.0,
        K_G_IS_harm=float(-dGIS_dT / (rho_mid * c_c_harm)), K_G_IS_harm_err=float(np.std(b_KG_IS_h)) if b_KG_IS_h else 0.0,
        R_ln_pl=float(-dlnGpl_dlnT / dlnsc_dlnT), R_ln_pl_err=float(np.std(b_Rln_pl)) if b_Rln_pl else 0.0,
        R_ln_pl_harm=float(-dlnGpl_dlnT / dlnsch_dlnT), R_ln_pl_harm_err=float(np.std(b_Rln_pl_h)) if b_Rln_pl_h else 0.0,
        K_G_pl=float(-dGpl_dT / (rho_mid * c_c)), K_G_pl_err=float(np.std(b_KG_pl)) if b_KG_pl else 0.0,
        K_G_pl_harm=float(-dGpl_dT / (rho_mid * c_c_harm)), K_G_pl_harm_err=float(np.std(b_KG_pl_h)) if b_KG_pl_h else 0.0,
        R_ln_acf=_safe_ratio(-dlnGacf_dlnT, dlnsc_dlnT) if np.isfinite(dlnGacf_dlnT) else None,
        R_ln_acf_harm=_safe_ratio(-dlnGacf_dlnT, dlnsch_dlnT) if np.isfinite(dlnGacf_dlnT) else None,
        K_G_acf=_safe_ratio(-dGacf_dT, rho_mid * c_c) if np.isfinite(dGacf_dT) else None,
        R_ln_fl=_safe_ratio(-dlnGfl_dlnT, dlnsc_dlnT) if np.isfinite(dlnGfl_dlnT) else None,
        R_ln_fl_harm=_safe_ratio(-dlnGfl_dlnT, dlnsch_dlnT) if np.isfinite(dlnGfl_dlnT) else None,
        fdt_ratio=fdt_ratio,
        swap_acc_min=swap_min, swap_acc_med=swap_med, swap_acc_max=swap_max,
        n_tau_pos=n_tau_pos, tau_min=tau_min, tau_max=tau_max,
        t_equil_lj=t_eq if np.isfinite(t_eq) else None,
        t_prod_lj=t_pr if np.isfinite(t_pr) else None,
        min_teq_over_tau=min_teq_over_tau if np.isfinite(min_teq_over_tau) else None,
        min_tprod_over_tau=min_tprod_over_tau if np.isfinite(min_tprod_over_tau) else None,
        Q6_max=q6_max if np.isfinite(q6_max) else None,
        indep_check=indep, aging_check=aging,
    )


def spectral_audit(spec_path, T_lo, T_hi):
    sp = load_csv(spec_path)
    Ts = sorted(sp["T"].unique())
    T1 = min(Ts, key=lambda x: abs(x - T_lo))
    T2 = min(Ts, key=lambda x: abs(x - T_hi))
    s1 = sp[sp["T"] == T1].sort_values("bin_lo").reset_index(drop=True)
    s2 = sp[sp["T"] == T2].sort_values("bin_lo").reset_index(drop=True)
    cum_cnt = np.cumsum(s1["cnt_bin"].values)
    soft_mask = s1["bin_hi"].values <= 4.6
    if np.sum(s1["cnt_bin"].values[soft_mask]) < 0.02:
        soft_mask = cum_cnt <= 0.12
        soft_mask[0] = True
    gna_tot_1 = float(np.sum(s1["G_NA_bin"].values))
    gna_soft_1 = float(np.sum(s1["G_NA_bin"].values[soft_mask]))
    d_gna_tot = float(np.sum(s2["G_NA_bin"].values - s1["G_NA_bin"].values))
    d_gna_soft = float(np.sum((s2["G_NA_bin"].values - s1["G_NA_bin"].values)[soft_mask]))
    cnt_soft = float(np.sum(s1["cnt_bin"].values[soft_mask]))
    d_lnw_tot = float(np.sum(s2["lnw_bin"].values - s1["lnw_bin"].values))
    d_lnw_soft = float(np.sum((s2["lnw_bin"].values - s1["lnw_bin"].values)[soft_mask]))
    w_cut = float(s1["bin_hi"].values[soft_mask][-1])
    return dict(
        T1=float(T1), T2=float(T2), w_cut=w_cut,
        soft_mode_frac=cnt_soft,
        soft_share_of_GNA=gna_soft_1 / max(gna_tot_1, 1e-9),
        dGNA_tot=d_gna_tot, dGNA_soft=d_gna_soft,
        soft_share_of_dGNA=(d_gna_soft / d_gna_tot) if abs(d_gna_tot) > 0.1 else np.nan,
        dlnw_tot=d_lnw_tot, dlnw_soft=d_lnw_soft,
        soft_share_of_dlnw=(d_lnw_soft / d_lnw_tot) if abs(d_lnw_tot) > 1e-3 else np.nan,
    )


def chi2_const_test(results, keys, val_key, err_key):
    vals = np.array([results[k]["window"][val_key] for k in keys], dtype=float)
    errs = np.array([results[k]["window"][err_key] for k in keys], dtype=float)
    w = 1.0 / np.maximum(errs, 1e-9) ** 2
    wmean = float(np.sum(w * vals) / np.sum(w))
    wmean_se = float(1.0 / np.sqrt(np.sum(w)))
    chi2 = float(np.sum(w * (vals - wmean) ** 2))
    dof = len(keys) - 1
    pval = float(chi2_dist.sf(chi2, dof)) if dof > 0 else 1.0
    birge = float(np.sqrt(chi2 / dof)) if dof > 0 else 0.0
    return dict(
        n=len(keys), dof=dof, weighted_mean=wmean, weighted_mean_se=wmean_se,
        chi2=chi2, p_value=pval, birge_ratio=birge,
        min_val=float(np.min(vals)), max_val=float(np.max(vals)),
    )


def main():
    data_dir = sys.argv[1] if len(sys.argv) > 1 else "submission/data"
    out_json = sys.argv[2] if len(sys.argv) > 2 else "submission/master_results.json"

    # Model registry: NVT MUST precede NPT of each model so exact/isomorph s_anh is mapped from NVT.
    # Windows match the fully equilibrated, finite-tau_alpha, healthy-PT-swap production ladders.
    specs = [
        ("KA_LJ NVT (r=1.20)",    "KA_LJ_NVT_r120_N256",  "ti_KA_LJ_N256.csv",  "NVT", 0.0,  0.52, 0.90, None, 1.15, None, None),
        ("KA_LJ NPT (P=10)",      "KA_LJ_NPT_P10_N256",   "ti_KA_LJ_N256.csv",  "NPT", 10.0, 0.62, 0.98, None, 1.25, None, None),
        ("KA_LJ NPT (P=0)",       "KA_LJ_NPT_P0_N256",    "ti_KA_LJ_N256.csv",  "NPT", 0.0,  0.36, 0.54, "KA_LJ_P0_anchor_liq_N256", 0.77, None, None),
        ("KA_WCA NVT (r=1.20)",   "KA_WCA_NVT_r120_N256", "ti_KA_WCA_N256.csv", "NVT", 0.0,  0.37, 0.72, None, 0.95, None, None),
        ("KA_WCA NPT (P=10)",     "KA_WCA_NPT_P10_N256",  "ti_KA_WCA_N256.csv", "NPT", 10.0, 0.34, 0.53, None, 0.85, None, None),
        ("WAHN NVT (r=0.75)",     "WAHN_NVT_r075_N256",   "ti_WAHN_N256.csv",   "NVT", 0.0,  0.62, 1.08, None, 1.35, None, None),
        ("WAHN NPT (P=5)",        "WAHN_NPT_P5_N256",     "ti_WAHN_N256.csv",   "NPT", 5.0,  0.59, 0.88, None, 1.35, None, None),
        ("WAHN NPT (P=0)",        "WAHN_NPT_P0_N256",     "ti_WAHN_N256.csv",   "NPT", 0.0,  0.40, 0.58, "WAHN_P0_anchor_liq_N256", 0.78, None, None),
        ("IPL6 NVT (r=1.00)",     "IPL6_NVT_r100_N256",   "ti_IPL6_N256.csv",   "NVT", 0.0,  0.21, 0.40, None, 0.58, None, None),
        ("IPL6 NPT (P=21)",       "IPL6_NPT_P21_N256",    "ti_IPL6_N256.csv",   "NPT", 21.0, 0.24, 0.40, None, 0.60, None, None),
        ("IPL12 NVT (r=1.20)",    "IPL12_NVT_r120_N256",  "ti_IPL12_N256.csv",  "NVT", 0.0,  0.84, 1.30, None, 1.65, None, None),
        ("IPL12 NPT (P=42)",      "IPL12_NPT_P42_N256",   "ti_IPL12_N256.csv",  "NPT", 42.0, 0.78, 1.30, None, 1.65, None, None),
        ("IPL12 NPT (P=84)",      "IPL12_NPT_P84_N256",   "ti_IPL12_N256.csv",  "NPT", 84.0, 1.35, 2.27, None, 2.88, 12.0, 6.0),
        ("IPL18 NVT (r=1.20)",    "IPL18_NVT_r120_N256",  "ti_IPL18_N256.csv",  "NVT", 0.0,  1.25, 2.05, None, 2.60, None, None),
        ("IPL18 NPT (P=50)",      "IPL18_NPT_P50_N256",   "ti_IPL18_N256.csv",  "NPT", 50.0, 1.30, 1.95, None, 2.45, None, None),
    ]

    results = {}
    dfs = {}
    nvt_anh_fits = {}

    print(
        f"{'Model/Ensemble':20s} | {'T_win':9s} | {'R_IS(sc)':11s} | {'R_IS(sch)':11s} | "
        f"{'K_IS(sc)':10s} | {'K_IS(sch)':10s} | {'R_SF(sc)':11s} | {'c_c/h':9s} | "
        f"{'cPEL/h':9s} | {'dGB':6s} | {'-dGNA':6s} | {'-ddGth':6s}"
    )
    print("-" * 155)
    for label, pref, tif, ens, P, tlo, thi, anch, tanh_c, ipl_n, t_ti in specs:
        sp = os.path.join(data_dir, f"{pref}_summary.csv")
        tp = os.path.join(data_dir, tif)
        if not (os.path.exists(sp) and os.path.exists(tp)):
            continue
        adf = load_csv(os.path.join(data_dir, f"{anch}_summary.csv")) if anch else None
        df_raw = load_csv(sp)
        ti_df = load_csv(tp)
        mkey = label.split()[0]
        df_full, anh_info, ti_meta = integrate_entropy_pchip(
            df_raw, ti_df, ens, P, adf, N_part=256, T_anh_cut=tanh_c,
            ipl_n_ref=ipl_n, T_ti_ref=t_ti,
            nvt_anh_fit=nvt_anh_fits.get(mkey), model_key=mkey,
        )
        if ens == "NVT":
            nvt_anh_fits[mkey] = anh_info
        ws = window_summary(df_full, tlo, thi, ens, P, ti_meta=ti_meta)
        spec_p = os.path.join(data_dir, f"{pref}_spectra.csv")
        sa = spectral_audit(spec_p, tlo, thi) if os.path.exists(spec_p) else {}
        results[label] = dict(window=ws, anh_info=anh_info, spectral=sa)
        dfs[label] = df_full
        print(
            f"{label:20s} | {ws['T_lo']:.2f}-{ws['T_hi']:.2f} | "
            f"{ws['R_ln_IS']:+5.2f}±{ws['R_ln_IS_err']:4.2f} | "
            f"{ws['R_ln_IS_harm']:+5.2f}±{ws['R_ln_IS_harm_err']:4.2f} | "
            f"{ws['K_G_IS']:+5.1f}±{ws['K_G_IS_err']:4.1f} | "
            f"{ws['K_G_IS_harm']:+5.1f}±{ws['K_G_IS_harm_err']:4.1f} | "
            f"{ws['R_ln_pl']:+5.2f}±{ws['R_ln_pl_err']:4.2f} | "
            f"{ws['c_c']:4.2f}/{ws['c_c_harm']:4.2f} | "
            f"{ws['c_c_pel_full']:4.2f}/{ws['c_c_pel_harm']:4.2f} | "
            f"{ws['dGB_dT']:+6.2f} | {ws['neg_dGNA_dT']:+6.2f} | {ws['neg_ddGth_dT']:+6.2f}"
        )

    # =========================================================================
    # LIKE-FOR-LIKE CHI-SQUARE TESTS (SEPARATE NPT vs NVT) -- REVIEWER POINT 1
    # =========================================================================
    print("\n=== LIKE-FOR-LIKE MATERIAL-INDEPENDENCE TESTS (SEPARATE CONSTANT-P vs CONSTANT-V) ===")
    npt_all = [k for k in results if "NPT" in k]
    npt_uniq = [k for k in npt_all if "P=84" not in k]  # exclude IPL12 P=84 scaling control duplicate
    npt_posP = [k for k in npt_uniq if "P=0" not in k]  # positive-pressure compressed isobars only
    nvt_all = [k for k in results if "NVT" in k]
    like_for_like = {}
    for gname, gkeys in [
        ("NPT_unique_8", npt_uniq),
        ("NPT_posP_6", npt_posP),
        ("NPT_all_9", npt_all),
        ("NVT_all_6", nvt_all),
    ]:
        if len(gkeys) < 2:
            continue
        print(f"\n  [{gname}: {', '.join(gkeys)}]")
        like_for_like[gname] = {}
        for mk, ek in [
            ("R_ln_IS", "R_ln_IS_err"),
            ("R_ln_IS_harm", "R_ln_IS_harm_err"),
            ("K_G_IS", "K_G_IS_err"),
            ("K_G_IS_harm", "K_G_IS_harm_err"),
            ("R_ln_pl", "R_ln_pl_err"),
            ("R_ln_pl_harm", "R_ln_pl_harm_err"),
            ("K_G_pl", "K_G_pl_err"),
            ("K_G_pl_harm", "K_G_pl_harm_err"),
        ]:
            st = chi2_const_test(results, gkeys, mk, ek)
            like_for_like[gname][mk] = st
            print(
                f"    {mk:13s}: wmean={st['weighted_mean']:6.3f}±{st['weighted_mean_se']:.3f} | "
                f"chi2={st['chi2']:7.2f} (dof={st['dof']}, p={st['p_value']:.2e}, Birge={st['birge_ratio']:.2f}) | "
                f"range=[{st['min_val']:.3f}, {st['max_val']:.3f}]"
            )

    # Specific well-determined like-for-like pairwise contrasts (never dividing by near-zero values!)
    pairwise_contrasts = []
    contrast_pairs = [
        ("KA_LJ NPT (P=0)",   "KA_LJ NPT (P=10)",   "Same liquid (KA_LJ), P=0 vs P=10"),
        ("WAHN NPT (P=0)",    "WAHN NPT (P=5)",     "Same liquid (WAHN), P=0 vs P=5"),
        ("KA_LJ NPT (P=10)",  "KA_WCA NPT (P=10)",  "Matched pressure P=10, KA_LJ vs KA_WCA"),
        ("KA_LJ NPT (P=0)",   "KA_WCA NPT (P=10)",  "NPT range: KA_LJ P=0 vs KA_WCA P=10"),
        ("IPL6 NPT (P=21)",   "KA_WCA NPT (P=10)",  "Compressed NPT: soft IPL6 vs steep KA_WCA"),
        ("IPL6 NPT (P=21)",   "IPL12 NPT (P=42)",   "Compressed IPL NPT: n=6 vs n=12"),
        ("IPL12 NPT (P=42)",  "IPL12 NPT (P=84)",   "IPL12 scaling control: P=42 vs P=84"),
    ]
    print("\n  [Key Like-for-Like Pairwise Contrasts]")
    for k1, k2, desc in contrast_pairs:
        if k1 in results and k2 in results:
            w1, w2 = results[k1]["window"], results[k2]["window"]
            entry = dict(pair=f"{k1} vs {k2}", desc=desc)
            parts = []
            for mk, ek in [("R_ln_IS", "R_ln_IS_err"), ("R_ln_IS_harm", "R_ln_IS_harm_err"),
                           ("K_G_IS", "K_G_IS_err"), ("K_G_IS_harm", "K_G_IS_harm_err")]:
                v1, e1, v2, e2 = w1[mk], w1[ek], w2[mk], w2[ek]
                z = (v2 - v1) / max(np.hypot(e1, e2), 1e-9)
                rat = (v2 / v1) if (abs(v1) > 3.0 * e1 and abs(v2) > 3.0 * e2) else np.nan
                entry[mk] = dict(v1=v1, e1=e1, v2=v2, e2=e2, z=float(z), ratio=float(rat) if np.isfinite(rat) else None)
                rstr = f"({rat:.2f}x)" if np.isfinite(rat) else ""
                parts.append(f"{mk}: {v1:.2f}±{e1:.2f} vs {v2:.2f}±{e2:.2f} [z={z:+.1f}]{rstr}")
            pairwise_contrasts.append(entry)
            print(f"    {desc:40s} | " + " | ".join(parts))

    # =========================================================================
    # EQUILIBRATION, TAU_ALPHA, SWAP ACCEPTANCE, AGING & INDEPENDENT-START AUDIT
    # =========================================================================
    print("\n=== EQUILIBRATION AUDIT (tau_alpha, PT swap_acc, aging, hot-vs-anneal, Q6, FDT) ===")
    print(
        f"{'Model/Ensemble':20s} | {'tau>0':5s} | {'tau_range':13s} | {'t_eq/tau':8s} | {'t_pr/tau':8s} | "
        f"{'swap_int':11s} | {'Q6_max':6s} | {'FDT':5s} | {'z_ind(ep/eI/GI/sh)':18s} | {'z_age(ep/GI)':12s}"
    )
    tot_pts = 0
    tot_tau_pos = 0
    for label, entry in results.items():
        w = entry["window"]
        tot_pts += w["n_pts"]
        tot_tau_pos += w["n_tau_pos"]
        ic = w["indep_check"]
        ag = w["aging_check"]
        z_ind_s = f"{ic.get('z_rms_epot',0):.2f}/{ic.get('z_rms_eIS',0):.2f}/{ic.get('z_rms_GIS',0):.2f}/{ic.get('z_rms_sharm',0):.2f}"
        z_age_s = f"{ag.get('z_rms_epot',0):.2f}/{ag.get('z_rms_GIS',0):.2f}"
        teq_s = f"{w['min_teq_over_tau']:7.1f}x" if w["min_teq_over_tau"] is not None else "    n/a "
        tpr_s = f"{w['min_tprod_over_tau']:7.1f}x" if w["min_tprod_over_tau"] is not None else "    n/a "
        q6_s = f"{w['Q6_max']:.4f}" if w["Q6_max"] is not None else "   n/a"
        print(
            f"{label:20s} | {w['n_tau_pos']:2d}/{w['n_pts']:2d} | {w['tau_min']:5.1f}-{w['tau_max']:6.1f} | "
            f"{teq_s} | {tpr_s} | {w['swap_acc_min']:5.2f}-{w['swap_acc_max']:5.2f} | "
            f"{q6_s} | {w['fdt_ratio']:5.2f} | {z_ind_s:18s} | {z_age_s:12s}"
        )
    print(f"  TOTAL WINDOW POINTS WITH FINITE MEASURED tau_alpha: {tot_tau_pos} / {tot_pts}")

    # Elasticity-definition sensitivity comparison (G_IS vs G_SF vs G_pl_acf vs G_fluct)
    print("\n=== ELASTICITY-DEFINITION SENSITIVITY (G_IS vs G_SF vs direct G_pl_acf vs in-basin G_fluct) ===")
    print(f"{'Model/Ensemble':20s} | {'dlnGIS':7s} | {'dlnGSF':7s} | {'dlnGacf':7s} | {'dlnGfl':7s} | {'R_IS(h)':7s} | {'R_SF(h)':7s} | {'R_acf(h)':8s} | {'R_fl(h)':7s} | {'deIS/dT':11s}")
    for label, entry in results.items():
        w = entry["window"]
        s_acf = f"{w['dlnGacf_dlnT']:+7.2f}" if w["dlnGacf_dlnT"] is not None else "    n/a"
        s_fl  = f"{w['dlnGfl_dlnT']:+7.2f}" if w["dlnGfl_dlnT"] is not None else "    n/a"
        r_acf = f"{w['R_ln_acf_harm']:+8.2f}" if w["R_ln_acf_harm"] is not None else "     n/a"
        r_fl  = f"{w['R_ln_fl_harm']:+7.2f}" if w["R_ln_fl_harm"] is not None else "    n/a"
        print(
            f"{label:20s} | {w['dlnGIS_dlnT']:+7.2f} | {w['dlnGpl_dlnT']:+7.2f} | {s_acf} | {s_fl} | "
            f"{w['R_ln_IS_harm']:+7.2f} | {w['R_ln_pl_harm']:+7.2f} | {r_acf} | {r_fl} | "
            f"{w['deIS_dT']:+5.2f}±{w['deIS_dT_err']:4.2f}"
        )

    # Exact Thermodynamic Path-Independence Checks (s_tot, s_c_harm, s_anh, s_c)
    print("\n=== THERMODYNAMIC PATH-INDEPENDENCE CHECKS (NVT vs NPT at crossing) ===")
    path_checks = []
    pairs = [
        ("KA_LJ NVT (r=1.20)",  "KA_LJ NPT (P=10)",  10.0),
        ("KA_WCA NVT (r=1.20)", "KA_WCA NPT (P=10)", 10.0),
        ("WAHN NVT (r=0.75)",   "WAHN NPT (P=5)",     5.0),
        ("IPL6 NVT (r=1.00)",   "IPL6 NPT (P=21)",   21.0),
        ("IPL12 NVT (r=1.20)",  "IPL12 NPT (P=42)",  42.0),
        ("IPL18 NVT (r=1.20)",  "IPL18 NPT (P=50)",  50.0),
    ]
    for lv, lp, Pt in pairs:
        if lv in dfs and lp in dfs:
            dv, dp = dfs[lv], dfs[lp]
            if dv["P"].min() - 0.1 <= Pt <= dv["P"].max() + 0.1:
                Tc = float(np.interp(Pt, dv["P"].values, dv["T"].values))
                sv = float(np.interp(Tc, dv["T"].values, dv["s_tot"].values))
                sp = float(np.interp(Tc, dp["T"].values, dp["s_tot"].values))
                rhop = float(np.interp(Tc, dp["T"].values, dp["rho"].values))
                rhov = float(dv["rho"].values[0])
                schv = float(np.interp(Tc, dv["T"].values, dv["s_c_harm"].values))
                schp = float(np.interp(Tc, dp["T"].values, dp["s_c_harm"].values))
                sav = float(np.interp(Tc, dv["T"].values, dv["s_anh"].values))
                sap = float(np.interp(Tc, dp["T"].values, dp["s_anh"].values))
                scv = float(np.interp(Tc, dv["T"].values, dv["s_c"].values))
                scp = float(np.interp(Tc, dp["T"].values, dp["s_c"].values))
                print(
                    f"  {lv:20s} vs {lp:18s} @ T*={Tc:.4f} (rho={rhop:.4f}/{rhov:.4f}): "
                    f"ds_tot={sv-sp:+.4f} | ds_c_h={schv-schp:+.4f} | s_anh={sav:+.4f}/{sap:+.4f} | "
                    f"s_c={scv:.4f} vs {scp:.4f} (d={scv-scp:+.4f} k_B)"
                )
                path_checks.append(dict(
                    nvt=lv, npt=lp, T_cross=Tc, rho_nvt=rhov, rho_npt=rhop,
                    s_tot_nvt=sv, s_tot_npt=sp, ds_tot=sv - sp,
                    s_c_harm_nvt=schv, s_c_harm_npt=schp, ds_c_harm=schv - schp,
                    s_anh_nvt=sav, s_anh_npt=sap, s_c_nvt=scv, s_c_npt=scp, ds_c=scv - scp,
                ))

    # IPL12 Pressure-Invariance Control (P=42 vs P=84 fixed rc=2.0 AND P=84 scaled rc=1.909683)
    ipl12_control = {}
    if "IPL12 NPT (P=42)" in dfs and "IPL12 NPT (P=84)" in dfs:
        print("\n=== IPL(12) PRESSURE-INVARIANCE CONTROL (P=42 vs P=84 fixed rc=2.0, plus scaled rc=1.91) ===")
        d42, d84 = dfs["IPL12 NPT (P=42)"], dfs["IPL12 NPT (P=84)"]
        rc_path = os.path.join(data_dir, "IPL12_NPT_P84_rcscaled_N256_summary.csv")
        d84_rc = None
        if os.path.exists(rc_path) and "IPL12" in nvt_anh_fits:
            ti12 = load_csv(os.path.join(data_dir, "ti_IPL12_N256.csv"))
            d84_rc, _, ti_rc = integrate_entropy_pchip(
                load_csv(rc_path), ti12, "NPT", 84.0, None, 256, 2.88, 12.0, 6.0, nvt_anh_fits["IPL12"], "IPL12"
            )
            w84_rc = window_summary(d84_rc, 1.35, 2.27, "NPT", 84.0, ti_meta=ti_rc)
            ipl12_control["window_P84_rcscaled"] = w84_rc

        rows_ctrl = []
        z_gis_list, z_sch_list, z_sc_list = [], [], []
        for idx in range(7):
            r42, r84 = d42.iloc[idx], d84.iloc[idx]
            g42, eg42 = r42["G_IS"] / 42.0, r42["G_IS_err"] / 42.0
            g84, eg84 = r84["G_IS"] / 84.0, r84["G_IS_err"] / 84.0
            z_g = (g42 - g84) / np.hypot(eg42, eg84)
            z_sch = (r42["s_c_harm"] - r84["s_c_harm"]) / np.hypot(r42["s_c_harm_err"], r84["s_c_harm_err"])
            z_sc = (r42["s_c"] - r84["s_c"]) / np.hypot(r42["s_c_err"], r84["s_c_err"])
            z_gis_list.append(z_g); z_sch_list.append(z_sch); z_sc_list.append(z_sc)
            rc_str = ""
            if d84_rc is not None and idx < len(d84_rc):
                rrc = d84_rc.iloc[idx]
                rc_str = f" | rc_sc: eIS={rrc['e_IS']/2**0.8:.3f} GIS/P={rrc['G_IS']/84:.3f} sc={rrc['s_c']:.3f}"
            print(
                f"  T42={r42['T']:.2f} | rho={r42['rho']:.4f}/{r84['rho']/2**0.2:.4f} | "
                f"eIS={r42['e_IS']:.3f}/{r84['e_IS']/2**0.8:.3f} | "
                f"GB/P={r42['G_born_IS']/42:.3f}/{r84['G_born_IS']/84:.3f} | "
                f"GIS/P={g42:.3f}±{eg42:.3f} vs {g84:.3f}±{eg84:.3f} (z={z_g:+.2f}) | "
                f"sch={r42['s_c_harm']:.3f}/{r84['s_c_harm']:.3f} (z={z_sch:+.2f}) | "
                f"sc={r42['s_c']:.3f}/{r84['s_c']:.3f} (z={z_sc:+.2f}){rc_str}"
            )
            rows_ctrl.append(dict(
                T42=float(r42["T"]), T84_scaled=float(r84["T"] / 2**0.8),
                rho42=float(r42["rho"]), rho84_scaled=float(r84["rho"] / 2**0.2),
                GIS_P_42=float(g42), GIS_P_42_err=float(eg42),
                GIS_P_84=float(g84), GIS_P_84_err=float(eg84), z_GIS_P=float(z_g),
                sch42=float(r42["s_c_harm"]), sch84=float(r84["s_c_harm"]), z_sch=float(z_sch),
                sc42=float(r42["s_c"]), sc84=float(r84["s_c"]), z_sc=float(z_sc),
            ))
        chi2_g = float(np.sum(np.array(z_gis_list) ** 2))
        chi2_sch = float(np.sum(np.array(z_sch_list) ** 2))
        chi2_sc = float(np.sum(np.array(z_sc_list) ** 2))
        print(
            f"  Pointwise chi2 (7 pts): GIS/P chi2={chi2_g:.2f} (p={chi2_dist.sf(chi2_g,7):.2f}) | "
            f"s_c_harm chi2={chi2_sch:.2f} (p={chi2_dist.sf(chi2_sch,7):.2f}) | "
            f"s_c chi2={chi2_sc:.2f} (p={chi2_dist.sf(chi2_sc,7):.2f})"
        )
        ipl12_control["rows"] = rows_ctrl
        ipl12_control["chi2_GIS_P"] = chi2_g
        ipl12_control["chi2_sch"] = chi2_sch
        ipl12_control["chi2_sc"] = chi2_sc

    print("\n=== SPECTRAL SOFT-MODE AUDIT (LOW-FREQUENCY SOFT MODES vs BULK SPECTRUM) ===")
    for label, entry in results.items():
        s = entry.get("spectral", {})
        if s:
            print(
                f"  {label:22s} | w<{s['w_cut']:4.1f} ({100*s['soft_mode_frac']:4.1f}% modes) | "
                f"G_NA_soft/G_NA={100*s['soft_share_of_GNA']:5.1f}% | "
                f"dGNA={s['dGNA_tot']:+6.2f} (soft:{s['dGNA_soft']:+6.2f}) | "
                f"dlnw={s['dlnw_tot']:+6.3f} (soft:{s['dlnw_soft']:+6.3f})"
            )

    print("\n=== ROSKILDE / IPL ISOBARIC-ISOCHORIC GAP THEOREM CHECK (Theorem 2) ===")
    iso_checks = []
    for lv, lp, Pt in pairs:
        if lv in results and lp in results:
            wv = results[lv]["window"]
            wp = results[lp]["window"]
            mkey = lv.split()[0]
            gam_th = GAMMA_MAP[mkey]
            gap_pred_sc  = (1.0 + gam_th) * wp["alphaP_T"] / max(wp["dlnsc_dlnT"], 1e-4)
            gap_pred_sch = (1.0 + gam_th) * wp["alphaP_T"] / max(wp["dlnsch_dlnT"], 1e-4)
            gap_obs_IS   = wp["R_ln_IS"] - wv["R_ln_IS"]
            gap_err_IS   = float(np.hypot(wp["R_ln_IS_err"], wv["R_ln_IS_err"]))
            gap_obs_IS_h = wp["R_ln_IS_harm"] - wv["R_ln_IS_harm"]
            gap_err_IS_h = float(np.hypot(wp["R_ln_IS_harm_err"], wv["R_ln_IS_harm_err"]))
            gap_obs_pl   = wp["R_ln_pl"] - wv["R_ln_pl"]
            gap_err_pl   = float(np.hypot(wp["R_ln_pl_err"], wv["R_ln_pl_err"]))
            print(
                f"  {mkey:6s} (gamma={gam_th:.2f}, aP*T={wp['alphaP_T']:.3f}): "
                f"[s_c] Pred={gap_pred_sc:+.2f} Obs(G_IS)={gap_obs_IS:+.2f}±{gap_err_IS:.2f} Obs(G_SF)={gap_obs_pl:+.2f}±{gap_err_pl:.2f} | "
                f"[s_c_h] Pred={gap_pred_sch:+.2f} Obs(G_IS)={gap_obs_IS_h:+.2f}±{gap_err_IS_h:.2f}"
            )
            iso_checks.append(dict(
                model=mkey, gamma=gam_th, alphaP_T=wp["alphaP_T"],
                pred_gap_sc=gap_pred_sc, obs_gap_IS_sc=gap_obs_IS, err_IS_sc=gap_err_IS,
                obs_gap_pl_sc=gap_obs_pl, err_pl_sc=gap_err_pl,
                pred_gap_sch=gap_pred_sch, obs_gap_IS_sch=gap_obs_IS_h, err_IS_sch=gap_err_IS_h,
            ))

    # N=500 full-TI convergence check (KA_LJ NPT P=10)
    n500_kalj = os.path.join(data_dir, "conv", "KA_LJ_NPT_P10_N500_summary.csv")
    n500_ti = os.path.join(data_dir, "conv", "ti_KA_LJ_N500.csv")
    n500_summary = None
    if os.path.exists(n500_kalj) and os.path.exists(n500_ti) and "KA_LJ" in nvt_anh_fits:
        df500, _, ti500 = integrate_entropy_pchip(
            load_csv(n500_kalj), load_csv(n500_ti), "NPT", 10.0, None, N_part=500,
            nvt_anh_fit=nvt_anh_fits["KA_LJ"], model_key="KA_LJ",
        )
        w500 = window_summary(df500, 0.62, 0.98, "NPT", 10.0, ti_meta=ti500)
        n500_summary = w500
        print(
            f"\n=== N=500 FULL-TI CONVERGENCE CHECK (KA_LJ NPT P=10, T=0.62-0.98) ===\n"
            f"  N=500: s_c_mid={w500['s_c_mid']:.3f} (s_c_h={w500['s_c_harm_mid']:.3f}) | "
            f"G_IS_mid={w500['G_IS_mid']:.2f} | R_IS(sc)={w500['R_ln_IS']:+.2f}±{w500['R_ln_IS_err']:.2f} "
            f"(sch={w500['R_ln_IS_harm']:+.2f}±{w500['R_ln_IS_harm_err']:.2f}) | "
            f"K_IS(sc)={w500['K_G_IS']:+.1f}±{w500['K_G_IS_err']:.1f} | "
            f"dGB/dT={w500['dGB_dT']:+.2f} | deIS/dT={w500['deIS_dT']:+.4f}"
        )

    out_payload = dict(
        models=results,
        like_for_like=like_for_like,
        pairwise_contrasts=pairwise_contrasts,
        path_checks=path_checks,
        ipl12_control=ipl12_control,
        isomorph_checks=iso_checks,
        n500_kalj_p10=n500_summary,
    )
    with open(out_json, "w") as f:
        json.dump(out_payload, f, indent=2)
    print(f"\nSaved {len(results)} model analyses + checks to {out_json}")


if __name__ == "__main__":
    main()
