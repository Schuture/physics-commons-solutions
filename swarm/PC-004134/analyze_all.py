#!/usr/bin/env python3
"""
Master analysis, thermodynamic integration, exact identity verification,
4-term elasticity decomposition, elasticity-definition sensitivity audit
(G_IS vs G_SF vs G_pl_acf vs G_fluct), spectral soft-mode audit, and
equilibration/FDT checks for PC-004134 ("Microscopic relation between
plateau shear elasticity and loss of configurational entropy").
"""
import json
import os
import sys
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator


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


def integrate_entropy_pchip(
    df_in, ti_df, ens, P_target=0.0, anchor_df=None, N_part=256,
    T_anh_cut=None, ipl_n_ref=None, T_ti_ref=None,
    nvt_anh_fit=None, model_key=None
):
    """
    Compute exact s_tot(T), s_c_harm(T), and state-function-consistent s_c(T)
    along NVT or NPT path via PCHIP integration by parts over beta = 1/T.

    Anharmonic entropy s_anh(rho, T) handling (strictly state-function consistent):
      - NVT isochores: exact fixed-V Sciortino-Kob-Tartaglia (1999) integral of
        e_anh_eq(T) = epot - e_IS - 1.5*(1-1/N)*T = c2*T^2 + c3*T^3
        => s_anh^NVT(T) = 2*c2*T + 1.5*c3*T^2.
      - Pure IPL(n) NPT isobars: exact IPL scale invariance maps (rho, T) to
        T_iso = T*(rho_0/rho)^(n/3) on the NVT isochore, giving exact
        s_anh^NPT(rho, T) = s_anh^NVT(T_iso) and e_anh^NPT = (rho/rho_0)^(n/3) e_anh^NVT(T_iso).
      - Dense Roskilde-simple NPT isobars (KA_LJ P=10, KA_WCA P=10, WAHN P=5):
        maps s_anh via isomorph variable T_iso = T*(rho_0/rho)^gamma (strictly inside
        the NVT SKT fit window; preserves s_anh^NPT == s_anh^NVT at every NVT-NPT crossing).
      - Low-density cohesive P=0 NPT isobars (KA_LJ P=0, WAHN P=0): density drops
        outside the dense Roskilde-simple regime, so no fixed-V SKT or high-rho
        extrapolation is forced; s_anh = 0 (s_c = s_c_harm, explicitly flagged).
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
        s_err_top = ref_top["s_err"]
        assert abs(Ta[0] - T[-1]) / T[-1] < 1e-2, f"Anchor T={Ta[0]} != top liquid T={T[-1]}"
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
    cs = PchipInterpolator(b[::-1], y[::-1])

    s_tot = np.zeros_like(T)
    s_tot_err = np.zeros_like(T)
    for k in range(len(T)):
        I = cs.integrate(b[-1], b[k]) if k < len(T) - 1 else 0.0
        if ens == "NVT":
            s_ex_k = (s_tot_top - df["s_id"].values[-1]) + b[k] * y[k] - b[-1] * y[-1] - I
            s_tot[k] = df["s_id"].values[k] + s_ex_k
        else:
            s_tot[k] = s_tot_top + b[k] * y[k] - b[-1] * y[-1] - I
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
        # Cohesive P=0 NPT: outside dense isomorph domain; use exact s_c_harm cleanly without invalid fixed-V SKT
        df["s_anh"] = 0.0
        df["e_anh_fit"] = df["e_anh_eq"].values
        anh_info = dict(mode="harm_only_P0", c2=0.0, c3=0.0)

    df["s_c"] = df["s_c_harm"].values - df["s_anh"].values
    df["s_c_err"] = np.sqrt(df["s_c_harm_err"].values ** 2 + (0.25 * np.abs(df["s_anh"].values)) ** 2)
    df["h_IS"] = df["e_IS"].values + (P_target * df["v"].values if ens == "NPT" else 0.0)
    df["dG_th"] = df["G_IS"].values - df["G_pl"].values
    return df, anh_info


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


def window_summary(df, T_lo, T_hi, ens, P_target=0.0, n_boot=400, seed=42):
    """
    Compute equilibrium slopes, dimensionless coupling ratios (for BOTH exact
    s_c_harm and state-function-consistent s_c), 4-term elasticity decomposition,
    and elasticity-definition sensitivity (G_IS vs G_SF vs G_pl_acf vs G_fluct)
    over the caged supercooled window [T_lo, T_hi].
    Transparently excludes near-marginal quench outliers (G_IS <= 0 or
    G_IS_err > 0.5*G_IS) from G_IS/G_NA_IS fits instead of clamping log(1e-6).
    """
    sub = df[(df["T"] >= T_lo - 1e-6) & (df["T"] <= T_hi + 1e-6)].copy().reset_index(drop=True)
    if len(sub) < 3:
        raise ValueError(f"Window [{T_lo}, {T_hi}] has only {len(sub)} points!")
    T = sub["T"].values
    lnT = np.log(T)
    T_mid = float(np.sqrt(T[0] * T[-1]))
    rho_mid = float(np.interp(T_mid, T, sub["rho"].values))

    # Transparent outlier mask for near-marginal quenches (e.g. IPL6 NVT T=0.25, IPL6 P=21 T=0.23, IPL12 P=84 T=2.26)
    ok_is = (sub["G_IS"].values > 0.0) & (sub["G_IS_err"].values <= 0.5 * sub["G_IS"].values)
    masked_T = [float(t) for t in T[~ok_is]]
    if np.sum(ok_is) < 3:
        raise ValueError(f"Window [{T_lo}, {T_hi}] has <3 valid G_IS points after masking {masked_T}")

    # Entropy & thermodynamic slopes
    dsc_dT, sc_mid = fit_slope_at_mid(T, sub["s_c"].values, sub["s_c_err"].values)
    dsch_dT, sch_mid = fit_slope_at_mid(T, sub["s_c_harm"].values, sub["s_c_harm_err"].values)
    deIS_dT, _ = fit_slope_at_mid(T, sub["e_IS"].values, sub["e_IS_err"].values)
    dhIS_dT, _ = fit_slope_at_mid(T, sub["h_IS"].values, sub["e_IS_err"].values)
    drho_dT, _ = fit_slope_at_mid(T, sub["rho"].values)
    dlnw_dT, _ = fit_slope_at_mid(T, sub["mean_ln_w"].values, sub["mean_ln_w_err"].values)
    deanh_eq_dT, _ = fit_slope_at_mid(T, sub["e_anh_eq"].values)
    deanh_fit_dT, _ = fit_slope_at_mid(T, sub["e_anh_fit"].values)
    dsanh_dT, _ = fit_slope_at_mid(T, sub["s_anh"].values)

    # Elasticity slopes (G_IS, G_Born, G_NA on unmasked ok_is points for exact algebraic consistency)
    dGpl_dT, Gpl_mid = fit_slope_at_mid(T, sub["G_pl"].values, sub["G_pl_err"].values)
    dGIS_dT, GIS_mid = fit_slope_at_mid(T[ok_is], sub["G_IS"].values[ok_is], sub["G_IS_err"].values[ok_is])
    dGB_dT, GB_mid = fit_slope_at_mid(T[ok_is], sub["G_born_IS"].values[ok_is], sub["G_born_IS_err"].values[ok_is])
    dGNA_dT, GNA_mid = fit_slope_at_mid(T[ok_is], sub["G_NA_IS"].values[ok_is], sub["G_NA_IS_err"].values[ok_is])
    ddGth_dT = dGIS_dT - dGpl_dT

    # Log-log slopes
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

    # Sensitivity check: direct stress-ACF plateau G_pl_acf & in-basin G_fluct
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
    # Exact Theorem 3 identities:
    # For s_c_harm: c_c_harm = dhIS/dT + T*d(mean_ln_w)/dT + d(e_anh_eq)/dT  (exact, zero anharmonic fit!)
    # For s_c:      c_c      = dhIS/dT + T*d(mean_ln_w)/dT + d(e_anh_eq)/dT - T*d(s_anh)/dT
    c_c_pel_harm = dhIS_dT + T_mid * dlnw_dT + deanh_eq_dT
    c_c_pel_full = c_c_pel_harm - T_mid * dsanh_dT
    alphaP = -drho_dT / rho_mid

    # Bootstrap uncertainty propagation (both s_c and s_c_harm)
    rng = np.random.default_rng(seed)
    b_Rln_IS, b_Rln_IS_h, b_Rln_pl, b_Rln_pl_h = [], [], [], []
    b_KG_IS, b_KG_IS_h, b_KG_pl, b_KG_pl_h = [], [], [], []
    b_cc, b_cch, b_dGpl, b_dGIS = [], [], [], []
    for _ in range(n_boot):
        sc_b = sub["s_c"].values + rng.normal(0, sub["s_c_err"].values)
        sch_b = sub["s_c_harm"].values + rng.normal(0, sub["s_c_harm_err"].values)
        Gpl_b = sub["G_pl"].values + rng.normal(0, np.maximum(sub["G_pl_err"].values, 0.02 * sub["G_pl"].values))
        GIS_b = sub["G_IS"].values[ok_is] + rng.normal(
            0, np.maximum(sub["G_IS_err"].values[ok_is], 0.01 * sub["G_IS"].values[ok_is])
        )
        if np.any(sc_b <= 0.02) or np.any(sch_b <= 0.02) or np.any(Gpl_b <= 0.1) or np.any(GIS_b <= 0.1):
            continue
        s1, _ = fit_slope_at_mid(T, sc_b, sub["s_c_err"].values)
        sh1, _ = fit_slope_at_mid(T, sch_b, sub["s_c_harm_err"].values)
        g1, _ = fit_slope_at_mid(T, Gpl_b, sub["G_pl_err"].values)
        gi1, _ = fit_slope_at_mid(T[ok_is], GIS_b, sub["G_IS_err"].values[ok_is])
        lg1, _ = fit_slope_at_mid(lnT, np.log(Gpl_b), sub["G_pl_err"].values / sub["G_pl"].values)
        lgi1, _ = fit_slope_at_mid(lnT[ok_is], np.log(GIS_b), sub["G_IS_err"].values[ok_is] / sub["G_IS"].values[ok_is])
        ls1, _ = fit_slope_at_mid(lnT, np.log(sc_b), sub["s_c_err"].values / sub["s_c"].values)
        lsh1, _ = fit_slope_at_mid(lnT, np.log(sch_b), sub["s_c_harm_err"].values / sub["s_c_harm"].values)
        b_dGpl.append(g1)
        b_dGIS.append(gi1)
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

    # FDT & swap equilibration diagnostics
    y_col = "epot" if ens == "NVT" else "htot"
    dydT_all = np.gradient(df[y_col].values, df["T"].values)
    idx_win = (df["T"].values >= T_lo - 1e-6) & (df["T"].values <= T_hi + 1e-6)
    c_num_ref = dydT_all[idx_win] + (1.5 if ens == "NVT" else 0.0)
    fdt_ratio = float(np.mean(sub["c_fluct"].values) / np.mean(c_num_ref))
    swap_min = float(sub["swap_acc_up"].min()) if "swap_acc_up" in sub.columns else 0.0
    swap_max = float(sub["swap_acc_up"].max()) if "swap_acc_up" in sub.columns else 0.0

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
        deIS_dT=float(deIS_dT), dhIS_dT=float(dhIS_dT),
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
        # Primary exact-s_c_harm & state-function-consistent s_c ratios for G_IS
        R_ln_IS=float(-dlnGIS_dlnT / dlnsc_dlnT), R_ln_IS_err=float(np.std(b_Rln_IS)) if b_Rln_IS else 0.0,
        R_ln_IS_harm=float(-dlnGIS_dlnT / dlnsch_dlnT), R_ln_IS_harm_err=float(np.std(b_Rln_IS_h)) if b_Rln_IS_h else 0.0,
        K_G_IS=float(-dGIS_dT / (rho_mid * c_c)), K_G_IS_err=float(np.std(b_KG_IS)) if b_KG_IS else 0.0,
        K_G_IS_harm=float(-dGIS_dT / (rho_mid * c_c_harm)), K_G_IS_harm_err=float(np.std(b_KG_IS_h)) if b_KG_IS_h else 0.0,
        # Finite-T G_SF plateau ratios
        R_ln_pl=float(-dlnGpl_dlnT / dlnsc_dlnT), R_ln_pl_err=float(np.std(b_Rln_pl)) if b_Rln_pl else 0.0,
        R_ln_pl_harm=float(-dlnGpl_dlnT / dlnsch_dlnT), R_ln_pl_harm_err=float(np.std(b_Rln_pl_h)) if b_Rln_pl_h else 0.0,
        K_G_pl=float(-dGpl_dT / (rho_mid * c_c)), K_G_pl_err=float(np.std(b_KG_pl)) if b_KG_pl else 0.0,
        K_G_pl_harm=float(-dGpl_dT / (rho_mid * c_c_harm)), K_G_pl_harm_err=float(np.std(b_KG_pl_h)) if b_KG_pl_h else 0.0,
        # Direct C_sigma(t_pl) ACF & in-basin G_fluct sensitivity
        R_ln_acf=_safe_ratio(-dlnGacf_dlnT, dlnsc_dlnT) if np.isfinite(dlnGacf_dlnT) else None,
        R_ln_acf_harm=_safe_ratio(-dlnGacf_dlnT, dlnsch_dlnT) if np.isfinite(dlnGacf_dlnT) else None,
        K_G_acf=_safe_ratio(-dGacf_dT, rho_mid * c_c) if np.isfinite(dGacf_dT) else None,
        R_ln_fl=_safe_ratio(-dlnGfl_dlnT, dlnsc_dlnT) if np.isfinite(dlnGfl_dlnT) else None,
        R_ln_fl_harm=_safe_ratio(-dlnGfl_dlnT, dlnsch_dlnT) if np.isfinite(dlnGfl_dlnT) else None,
        fdt_ratio=fdt_ratio, swap_acc_min=swap_min, swap_acc_max=swap_max,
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


def main():
    data_dir = sys.argv[1] if len(sys.argv) > 1 else "submission/PC-004134/data"
    out_json = sys.argv[2] if len(sys.argv) > 2 else "submission/PC-004134/master_results.json"

    # Model registry: NVT entries MUST precede NPT entries of each model so exact/isomorph s_anh is mapped from NVT!
    # Caged supercooled windows exclude high-T normal-liquid states (tau_alpha < 0.8 for dense liquids).
    specs = [
        ("KA_LJ NVT (r=1.20)",    "KA_LJ_NVT_r120_N256",  "ti_KA_LJ_N256.csv",  "NVT", 0.0,  0.43, 0.90, None, 1.20, None, None),
        ("KA_LJ NPT (P=10)",      "KA_LJ_NPT_P10_N256",   "ti_KA_LJ_N256.csv",  "NPT", 10.0, 0.50, 0.98, None, 1.30, None, None),
        ("KA_LJ NPT (P=0)",       "KA_LJ_NPT_P0_N256",    "ti_KA_LJ_N256.csv",  "NPT", 0.0,  0.38, 0.57, "KA_LJ_P0_anchor_liq_N256", 0.77, None, None),
        ("KA_WCA NVT (r=1.20)",   "KA_WCA_NVT_r120_N256", "ti_KA_WCA_N256.csv", "NVT", 0.0,  0.30, 0.72, None, 1.00, None, None),
        ("KA_WCA NPT (P=10)",     "KA_WCA_NPT_P10_N256",  "ti_KA_WCA_N256.csv", "NPT", 10.0, 0.30, 0.53, None, 0.85, None, None),
        ("WAHN NVT (r=0.75)",     "WAHN_NVT_r075_N256",   "ti_WAHN_N256.csv",   "NVT", 0.0,  0.55, 1.08, None, 1.40, None, None),
        ("WAHN NPT (P=5)",        "WAHN_NPT_P5_N256",     "ti_WAHN_N256.csv",   "NPT", 5.0,  0.55, 0.85, None, 1.30, None, None),
        ("WAHN NPT (P=0)",        "WAHN_NPT_P0_N256",     "ti_WAHN_N256.csv",   "NPT", 0.0,  0.45, 0.60, "WAHN_P0_anchor_liq_N256", 0.78, None, None),
        ("IPL6 NVT (r=1.00)",     "IPL6_NVT_r100_N256",   "ti_IPL6_N256.csv",   "NVT", 0.0,  0.16, 0.40, None, 0.60, None, None),
        ("IPL6 NPT (P=21)",       "IPL6_NPT_P21_N256",    "ti_IPL6_N256.csv",   "NPT", 21.0, 0.16, 0.46, None, 0.70, None, None),
        ("IPL12 NVT (r=1.20)",    "IPL12_NVT_r120_N256",  "ti_IPL12_N256.csv",  "NVT", 0.0,  0.58, 1.25, None, 1.70, None, None),
        ("IPL12 NPT (P=42)",      "IPL12_NPT_P42_N256",   "ti_IPL12_N256.csv",  "NPT", 42.0, 0.58, 1.30, None, 1.75, None, None),
        ("IPL12 NPT (P=84)",      "IPL12_NPT_P84_N256",   "ti_IPL12_N256.csv",  "NPT", 84.0, 1.01, 2.26, None, 3.00, 12.0, 6.0),
        ("IPL18 NVT (r=1.20)",    "IPL18_NVT_r120_N256",  "ti_IPL18_N256.csv",  "NVT", 0.0,  1.05, 2.00, None, 3.50, None, None),
        ("IPL18 NPT (P=50)",      "IPL18_NPT_P50_N256",   "ti_IPL18_N256.csv",  "NPT", 50.0, 1.05, 1.75, None, 3.60, None, None),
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
        df_full, anh_info = integrate_entropy_pchip(
            df_raw, ti_df, ens, P, adf, N_part=256, T_anh_cut=tanh_c,
            ipl_n_ref=ipl_n, T_ti_ref=t_ti,
            nvt_anh_fit=nvt_anh_fits.get(mkey), model_key=mkey,
        )
        if ens == "NVT":
            nvt_anh_fits[mkey] = anh_info
        ws = window_summary(df_full, tlo, thi, ens, P)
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

    # Masked near-marginal quench outliers
    print("\n=== MASKED NEAR-MARGINAL QUENCH OUTLIERS (G_IS <= 0 or G_IS_err > 0.5*G_IS) ===")
    for label, entry in results.items():
        mt = entry["window"]["masked_GIS_T"]
        if mt:
            print(f"  {label:22s}: excluded T = {mt}")

    # Elasticity-definition sensitivity comparison (G_IS vs G_SF vs G_pl_acf vs G_fluct)
    print("\n=== ELASTICITY-DEFINITION SENSITIVITY (G_IS vs G_SF vs direct G_pl_acf vs in-basin G_fluct) ===")
    print(f"{'Model/Ensemble':20s} | {'dlnGIS':7s} | {'dlnGSF':7s} | {'dlnGacf':7s} | {'dlnGfl':7s} | {'R_IS(h)':7s} | {'R_SF(h)':7s} | {'R_acf(h)':8s} | {'R_fl(h)':7s} | {'FDT':5s} | {'swap':9s}")
    for label, entry in results.items():
        w = entry["window"]
        s_acf = f"{w['dlnGacf_dlnT']:+7.2f}" if w["dlnGacf_dlnT"] is not None else "    n/a"
        s_fl  = f"{w['dlnGfl_dlnT']:+7.2f}" if w["dlnGfl_dlnT"] is not None else "    n/a"
        r_acf = f"{w['R_ln_acf_harm']:+8.2f}" if w["R_ln_acf_harm"] is not None else "     n/a"
        r_fl  = f"{w['R_ln_fl_harm']:+7.2f}" if w["R_ln_fl_harm"] is not None else "    n/a"
        print(
            f"{label:20s} | {w['dlnGIS_dlnT']:+7.2f} | {w['dlnGpl_dlnT']:+7.2f} | {s_acf} | {s_fl} | "
            f"{w['R_ln_IS_harm']:+7.2f} | {w['R_ln_pl_harm']:+7.2f} | {r_acf} | {r_fl} | "
            f"{w['fdt_ratio']:5.2f} | {w['swap_acc_min']:.2f}-{w['swap_acc_max']:.2f}"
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

    if "IPL12 NPT (P=42)" in dfs and "IPL12 NPT (P=84)" in dfs:
        print("\n=== IPL(12) EXACT ISOBARIC PRESSURE-INVARIANCE CHECK (P=42 vs P=84 scaled by 2^(1/5), 2^(4/5), 2) ===")
        d42, d84 = dfs["IPL12 NPT (P=42)"], dfs["IPL12 NPT (P=84)"]
        for idx in range(min(6, len(d42), len(d84))):
            r42, r84 = d42.iloc[idx], d84.iloc[idx]
            print(
                f"  T42={r42['T']:.3f} vs T84/2^0.8={r84['T']/2**0.8:.3f} | "
                f"rho={r42['rho']:.4f} vs {r84['rho']/2**0.2:.4f} | "
                f"G_B={r42['G_born_IS']:.2f} vs {r84['G_born_IS']/2:.2f} | "
                f"G_IS={r42['G_IS']:.2f} vs {r84['G_IS']/2:.2f} | "
                f"G_SF={r42['G_pl']:.2f} vs {r84['G_pl']/2:.2f} | "
                f"s_ex={r42['s_ex']:.3f} vs {r84['s_ex']:.3f} | "
                f"s_c_h={r42['s_c_harm']:.3f} vs {r84['s_c_harm']:.3f} | "
                f"s_c={r42['s_c']:.3f} vs {r84['s_c']:.3f}"
            )

    # Exact Roskilde-Isomorph / IPL Theorem 2 Gap Check (for BOTH s_c and s_c_harm)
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

    # Also verify N=500 KA_LJ NPT P=10 convergence with exact same state-function-consistent s_anh
    n500_kalj = os.path.join(data_dir, "conv", "KA_LJ_NPT_P10_N500_summary.csv")
    n500_ti = os.path.join(data_dir, "conv", "ti_KA_LJ_N500.csv")
    n500_summary = None
    if os.path.exists(n500_kalj) and os.path.exists(n500_ti) and "KA_LJ" in nvt_anh_fits:
        df500, _ = integrate_entropy_pchip(
            load_csv(n500_kalj), load_csv(n500_ti), "NPT", 10.0, None, N_part=500,
            nvt_anh_fit=nvt_anh_fits["KA_LJ"], model_key="KA_LJ",
        )
        w500 = window_summary(df500, 0.50, 0.98, "NPT", 10.0)
        n500_summary = w500
        print(
            f"\n=== N=500 FULL-TI CONVERGENCE CHECK (KA_LJ NPT P=10, T=0.50-0.98) ===\n"
            f"  N=500: s_c_mid={w500['s_c_mid']:.3f} (s_c_h={w500['s_c_harm_mid']:.3f}) | "
            f"G_IS_mid={w500['G_IS_mid']:.2f} | R_IS(sc)={w500['R_ln_IS']:+.2f}±{w500['R_ln_IS_err']:.2f} "
            f"(sch={w500['R_ln_IS_harm']:+.2f}±{w500['R_ln_IS_harm_err']:.2f}) | "
            f"K_IS(sc)={w500['K_G_IS']:+.1f}±{w500['K_G_IS_err']:.1f} | "
            f"dGB/dT={w500['dGB_dT']:+.2f} | deIS/dT={w500['deIS_dT']:+.4f} (<0!)"
        )

    out_payload = dict(
        models=results, path_checks=path_checks,
        isomorph_checks=iso_checks, n500_kalj_p10=n500_summary,
    )
    with open(out_json, "w") as f:
        json.dump(out_payload, f, indent=2)
    print(f"\nSaved {len(results)} model analyses + checks to {out_json}")


if __name__ == "__main__":
    main()
