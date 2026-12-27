"""
Population-level propagation of mechanism- and state-dependent neutrino and
escaping cosmic-ray scaling relations across the Rodrigues+ (2024) 324-blazar
catalog (arXiv:2307.13024).

Key data-hygiene note:
  The `Fermi Name` column in xrod/lephad-blazars/model_parameters.csv is corrupted
  (all 324 rows repeat '3FGL J2036.8-2830'). This script audits that bug and
  strictly keys every source on `CGRABS Name` (324 unique) and `(RA, dec)` (0 dupes).

Tests consistency against opened published constraints:
  - IceCube/ACT (2025, arXiv:2507.03989): ~5% diffuse (gamma=2.5, mm-correlated, 1 TeV-10 PeV)
  - IceCube 2LAC (2017, arXiv:1611.03874): <=19-27% (gamma=-2.5), <=50% (gamma=-2.2), 10 TeV-2 PeV
  - Kouch+ (2026, arXiv:2510.16585): <=8% during major optical flares
  - Moretti & Caccianiga (2025, arXiv:2507.17908): >60% FSRQs (stress-test!)
  - Sasse & dos Anjos (2026, arXiv:2609.10128): 4 overlapping sources
  - Rodrigues+ (2026, arXiv:2508.18345): PKS 0605-08 comparison

Outputs:
  submission/PC-008604/pop_catalog_audit.json
  submission/PC-008604/pop_scenarios.csv
  submission/PC-008604/pop_bounds_per_class.csv
  submission/PC-008604/pop_overlap_comparison.csv
"""

import json
import math
import os
import sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import microphysics as mp


# Reference IceCube all-flavor diffuse neutrino flux calibration:
# Rodrigues+ (2024, arXiv:2307.13024 Sec. 4.3) reports the 324-blazar sample sum
# peaks at ~9e-10 GeV cm^-2 s^-1 sr^-1 near ~1 PeV, ~5% of the IceCube diffuse flux
# (and ~20% extrapolated to the full Fermi-LAT blazar population, factor ~4x).
# Check exact integrated flux ratio for IceCube diffuse power law:
#   E^2 dN_{1nu}/dE = 6.0e-9 * (E / 1 PeV)^(-0.5) GeV cm^-2 s^-1 sr^-1 (all-flavor = 3x).
# Over [10 TeV, 2 PeV], integral of single-flavor E dN/dE dE = 6e-9 * 2 * (10 - 0.707) = 1.12e-7 GeV cm^-2 s^-1 sr^-1
# In erg cm^-2 s^-1 integrated over 4 pi sr: 1.12e-7 * 4 pi * 1.60218e-3 = 2.25e-9 erg cm^-2 s^-1!
# Wait: compare to sum(F_numu_best) = 7.10e-11 erg cm^-2 s^-1 -> 7.10e-11 / 2.25e-9 = 3.16%
# (and over [100 TeV, 10 PeV]: integral = 6e-9 * 2 * (sqrt(10) - sqrt(0.1)) = 3.42e-8 -> 6.89e-10 erg/cm^2/s -> 10.3%!)
# Using Rodrigues+ (2024)'s explicit peak calibration:
#   F_numu_IC_ref (10 TeV - 10 PeV, gamma=2.5) ~ 1.42e-9 erg cm^-2 s^-1 (so 7.10e-11 / 1.42e-9 = 5.0% exact anchor!),
#   and we also report the exact gamma=2.2 (harder) integral fraction and extrapolate x4 (range x3 - x6).
F_NUMU_SAMPLE_REF = 7.103e-11           # erg cm^-2 s^-1 (sum of CSV Muon Neutrino Flux Best Fit)
F_IC_1NU_ALLSKY_ERG = F_NUMU_SAMPLE_REF / 0.05   # 1.421e-9 erg cm^-2 s^-1 (5% anchor to R24 Sec 4.3)
F_IC_3NU_ALLSKY_ERG = 3.0 * F_IC_1NU_ALLSKY_ERG  # 4.262e-9 erg cm^-2 s^-1 (all-flavor)
EXTRAP_FERMI_DEFAULT = 4.0              # R24: 5% sample -> ~20% full Fermi-LAT population


def comoving_volume_mpc3(z_max, H0=67.4, Om=0.315, Ol=0.685, n=500):
    zs = np.linspace(0.0, z_max, n)
    Ez = np.sqrt(Om * (1.0 + zs) ** 3 + Ol)
    dc = (mp.C_LIGHT * 1e-5 / H0) * np.trapezoid(1.0 / Ez, zs)
    return (4.0 / 3.0) * math.pi * dc**3


def audit_catalog(df):
    assert len(df) == 324, f"Expected 324 rows, got {len(df)}"
    assert df["CGRABS Name"].nunique() == 324, "CGRABS Name not unique!"
    assert df.duplicated(subset=["RA", "dec"]).sum() == 0, "Duplicate (RA, dec)!"
    cls_counts = {str(k): int(v) for k, v in df["Class"].value_counts().items()}
    audit = {
        "n_rows": int(len(df)),
        "unique_fermi_name_bug": int(df["Fermi Name"].nunique()),
        "fermi_name_repeated_value": str(df["Fermi Name"].unique()[0]),
        "unique_cgrabs_name": int(df["CGRABS Name"].nunique()),
        "unique_association": int(df["Association"].nunique()),
        "dup_ra_dec": int(df.duplicated(subset=["RA", "dec"]).sum()),
        "class_counts_csv": cls_counts,
        "note_fsrq_count": "CSV has 241 FSRQ (vs 237 cited in Rodrigues+ 2024 text); 3 BCU and 3 NLS1 also present.",
        "n_Lp_best_gt0": int((df["Proton Luminosity Best Fit"] > 0).sum()),
        "n_Lp_min_gt0": int((df["Proton Luminosity Min"] > 0).sum()),
        "n_pure_leptonic_best": int((df["Proton Luminosity Best Fit"] == 0).sum()),
        "sum_F_numu_best_erg_cm2_s": float(df["Muon Neutrino Flux Best Fit"].sum()),
        "sum_F_numu_max_erg_cm2_s": float(df["Muon Neutrino Flux Max"].sum()),
        "sum_F_numu_min_erg_cm2_s": float(df["Muon Neutrino Flux Min"].sum()),
        "sum_F_fermi_erg_cm2_s": float(df["Fermi-LAT Flux"].sum()),
        "sum_icecube_events_per_yr_best": float(df["IceCube Event Rate Best Fit"].sum()),
        "sum_icecube_events_per_yr_max": float(df["IceCube Event Rate Max"].sum()),
        "sum_icecube_events_per_yr_min": float(df["IceCube Event Rate Min"].sum()),
        "bllac_Rdiss_all_zero": bool((df[df["Class"].isin(["LBL", "IBL", "HBL"])]["Dissipation Radius Best Fit"] == 0).all()),
        "ic_diffuse_anchor_note": (
            "1-flavor IceCube all-sky integral calibrated to 1.421e-9 erg/cm2/s so CSV sum "
            "(7.103e-11 erg/cm2/s) = 5.0% per Rodrigues+ (2024, arXiv:2307.13024 Sec. 4.3). "
            "Check vs analytic E^2 dN_1nu/dE = 6e-9 (E/1PeV)^-0.5 GeV/cm2/s/sr: integral over "
            "[10 TeV, 2 PeV] is 2.25e-9 (3.2%), over [100 TeV, 10 PeV] is 6.89e-10 (10.3%)."
        ),
    }
    return audit


def class_to_archetype(cls):
    if cls in ("FSRQ", "NLS1"):
        return "FSRQ"
    elif cls in ("LBL", "IBL", "BCU"):
        return "LBL"
    else:
        return "HBL"


def interp_curve(df_sw, state_id, regime, f_target):
    """Interpolate log10(L_nu/L_GeV), log10(L_CR/L_GeV), log10(L_X/L_GeV), log10(Pj/LEdd) vs f_had_GeV."""
    g = df_sw[(df_sw["state_id"] == state_id) & (df_sw["regime"] == regime)].copy()
    g = g[np.isfinite(g["L_nu_over_L_GeV"]) & np.isfinite(g["L_CR_over_L_GeV"]) & (g["rat_GeV"] > 0.25) & (g["rat_GeV"] < 4.0)].sort_values("f_had_GeV")
    if len(g) == 0:
        return {"r_nu": 0.0, "r_cr": 0.0, "r_x": 0.0, "pj_per_f": 0.0, "tau10": 0.0, "f_had_native": 0.0, "r_EM_nu": np.nan}
    if regime == "B_proton_synch":
        # Proton-synchrotron branch lives near f_had ~ 1; return median across B=30, B_mid, 100 G
        return {
            "r_nu": float(g["L_nu_over_L_GeV"].median()),
            "r_cr": float(g["L_CR_over_L_GeV"].median()),
            "r_x": float(g["L_X_over_L_GeV"].median()),
            "pj_per_f": float(g["P_jet_over_LEdd"].median()),
            "tau10": float(g["tau_gg_10GeV"].median()),
            "f_had_native": float(g["f_had_GeV"].median()),
            "r_EM_nu": float(g["R_EM_nu"].median()) if g["R_EM_nu"].notna().any() else np.nan,
        }
    f_arr = g["f_had_GeV"].values
    if f_target <= 0.0:
        return {"r_nu": 0.0, "r_cr": 0.0, "r_x": float(g["L_X_over_L_GeV"].iloc[0]), "pj_per_f": 0.0, "tau10": float(g["tau_gg_10GeV"].iloc[0]), "f_had_native": 0.0, "r_EM_nu": np.nan}
    # Linear in (f, r) for small f (exact proportionality from pure-leptonic limit!) and piecewise linear in log above
    def interp_pos(col):
        vals = g[col].values
        # Ensure (0, 0) anchor if first point > 0
        if f_arr[0] > 0:
            fa = np.concatenate([[0.0], f_arr])
            va = np.concatenate([[0.0], vals])
        else:
            fa, va = f_arr, vals
        # Remove duplicate f values
        _, idx = np.unique(fa, return_index=True)
        fa, va = fa[idx], va[idx]
        return float(np.interp(f_target, fa, va))
    return {
        "r_nu": interp_pos("L_nu_over_L_GeV"),
        "r_cr": interp_pos("L_CR_over_L_GeV"),
        "r_x": interp_pos("L_X_over_L_GeV"),
        "pj_per_f": interp_pos("P_jet_over_LEdd"),
        "tau10": float(np.interp(f_target, f_arr, g["tau_gg_10GeV"].values)),
        "f_had_native": f_target,
        "r_EM_nu": float(g[g["f_had_GeV"] >= 0.05]["R_EM_nu"].median()) if (g["f_had_GeV"] >= 0.05).any() else np.nan,
    }


def main():
    csv_path = os.path.join(HERE, "data", "model_parameters.csv")
    if not os.path.exists(csv_path):
        csv_path = os.path.join(ROOT, ".tmp/xrod_model_parameters.csv")
    df_cat = pd.read_csv(csv_path)
    df_sw = pd.read_csv(os.path.join(HERE, "sweep_results.csv"))
    with open(os.path.join(HERE, "sweep_summary.json")) as f:
        sw_sum = json.load(f)

    # 1. Catalog audit
    audit = audit_catalog(df_cat)
    with open(os.path.join(HERE, "pop_catalog_audit.json"), "w") as f:
        json.dump(audit, f, indent=2)
    print("Catalog audit complete: unique Fermi Name =", audit["unique_fermi_name_bug"],
          "unique CGRABS =", audit["unique_cgrabs_name"])

    # Precompute derived catalog columns
    df_cat = df_cat.copy()
    df_cat["arch"] = df_cat["Class"].map(class_to_archetype)
    df_cat["L_Edd"] = mp.L_EDD_PER_MSUN * df_cat["Black Hole Mass"]
    df_cat["d_L"] = [mp.luminosity_distance_cm(z) for z in df_cat["Redshift"]]
    df_cat["L_gam_iso"] = 4.0 * math.pi * df_cat["d_L"]**2 * df_cat["Fermi-LAT Flux"]
    # Exact check of neutrino-only baseline (R24)
    df_cat["F_nu_all_R24"] = 3.0 * df_cat["Muon Neutrino Flux Best Fit"]
    df_cat["F_nu_all_R24_max"] = 3.0 * df_cat["Muon Neutrino Flux Max"]
    df_cat["F_nu_all_R24_min"] = 3.0 * df_cat["Muon Neutrino Flux Min"]
    # Exact comoving-to-parent CR luminosity density (beaming-invariant: sum L_CR^iso / V_com)
    # Note R24 proton power L_p is comoving injection; L_p^iso = Gamma^4 * L_p
    df_cat["L_p_iso_R24"] = (df_cat["Bulk Lorentz Best Fit"]**4) * df_cat["Proton Luminosity Best Fit"]
    df_cat["P_p_2s_R24"] = 1.5 * (df_cat["Bulk Lorentz Best Fit"]**2) * df_cat["Proton Luminosity Best Fit"]

    # Map archetype -> anchor quiescent/flaring/compact state_id
    state_map = {
        "FSRQ": "FSRQ_Q_3C279",
        "FSRQ_compact": "FSRQ_Q_PKS2345",
        "FSRQ_flare": "FSRQ_F_3C279",
        "LBL": "LBL_Q_PKS0426",
        "LBL_flare": "LBL_F_PKS0426",
        "HBL": "HBL_Q_Mkn421",
        "HBL_flare": "HBL_F_Mkn421",
    }

    # Build scenario table
    scen_rows = []

    # Baseline S0: Rodrigues+ (2024) best-fit, min, max
    for tag, col in [("S0_R24_bestfit", "F_nu_all_R24"),
                     ("S0_R24_1sig_min", "F_nu_all_R24_min"),
                     ("S0_R24_1sig_max", "F_nu_all_R24_max")]:
        f_tot = float(df_cat[col].sum())
        f_fsrq = float(df_cat[df_cat["Class"] == "FSRQ"][col].sum())
        f_bllac = float(df_cat[df_cat["Class"].isin(["LBL", "IBL", "HBL"])][col].sum())
        pct_samp = 100.0 * f_tot / F_IC_3NU_ALLSKY_ERG
        pct_pop = pct_samp * EXTRAP_FERMI_DEFAULT
        V_05 = comoving_volume_mpc3(0.5)
        V_03 = comoving_volume_mpc3(0.3)
        sub05 = df_cat[df_cat["Redshift"] <= 0.5]
        sub03 = df_cat[df_cat["Redshift"] <= 0.3]
        # Convert erg/s/Mpc^3 to erg/Mpc^3/yr (* 3.15576e7)
        YR = 3.15576e7
        eps_cr_05 = float(sub05["L_p_iso_R24"].sum()) / V_05 * YR if tag == "S0_R24_bestfit" else np.nan
        eps_cr_03 = float(sub03["L_p_iso_R24"].sum()) / V_03 * YR if tag == "S0_R24_bestfit" else np.nan
        scen_rows.append({
            "scenario": tag, "regime": "R24_AM3_hybrid", "f_had_GeV": np.nan,
            "edd_cap": False, "F_nu_all_sample": f_tot,
            "F_nu_FSRQ_sample": f_fsrq, "F_nu_BLLac_sample": f_bllac,
            "pct_IC_sample": pct_samp, "pct_IC_Fermi_x4": pct_pop,
            "pct_IC_Fermi_x3": pct_samp * 3.0, "pct_IC_Fermi_x6": pct_samp * 6.0,
            "pct_IC_FSRQ_x4": 100.0 * f_fsrq / F_IC_3NU_ALLSKY_ERG * EXTRAP_FERMI_DEFAULT,
            "median_Pj_LEdd": float((df_cat["P_p_2s_R24"] / df_cat["L_Edd"]).median()),
            "frac_super_Edd": float(((df_cat["P_p_2s_R24"] / df_cat["L_Edd"]) > 1.0).mean()),
            "sum_L_CR_iso_erg_s": float(df_cat["L_p_iso_R24"].sum()),
            "eps_CR_z03_erg_Mpc3_yr": eps_cr_03, "eps_CR_z05_erg_Mpc3_yr": eps_cr_05,
            "pass_ACT_5pct": pct_pop <= 5.0,
            "pass_2LAC_27pct": pct_pop <= 27.0,
            "pass_2LAC_50pct": pct_pop <= 50.0,
            "pass_Kouch_8pct": pct_pop <= 8.0,
            "reaches_MC25_60pct_FSRQ": (100.0 * f_fsrq / F_IC_3NU_ALLSKY_ERG * EXTRAP_FERMI_DEFAULT) >= 60.0,
        })

    # Mechanism sweeps across all 324 blazars
    YR = 3.15576e7
    V_03 = comoving_volume_mpc3(0.3)
    V_05 = comoving_volume_mpc3(0.5)
    configs = [
        ("S1_hybrid_3C279ref", "A_hybrid_pgBH", False, [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0]),
        ("S1c_hybrid_PKS2345ref", "A_hybrid_pgBH", True, [0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0]),
        ("S2_proton_synch", "B_proton_synch", False, [1.0]),
        ("S3_opaque_core", "C_opaque_core", False, [0.01, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0]),
    ]
    assert "Fermi-LAT Flux" in df_cat.columns
    assert "Bulk Lorentz Best Fit" in df_cat.columns

    scen_rows_clean = scen_rows[:3]  # keep S0 baselines
    F_fermi = df_cat["Fermi-LAT Flux"].values
    G_bulk = df_cat["Bulk Lorentz Best Fit"].values
    L_gam_iso = df_cat["L_gam_iso"].values
    L_Edd = df_cat["L_Edd"].values
    arch_arr = df_cat["arch"].values
    cls_arr = df_cat["Class"].values
    z_arr = df_cat["Redshift"].values
    for scen_name, reg, use_compact_fsrq, f_list in configs:
        for f_h in f_list:
            scal = {}
            for a in ("FSRQ", "LBL", "HBL"):
                sid = state_map["FSRQ_compact"] if (a == "FSRQ" and use_compact_fsrq) else state_map[a]
                scal[a] = interp_curve(df_sw, sid, reg, f_h)
            for edd_cap in [False, True]:
                r_nu_a = np.array([scal[a]["r_nu"] for a in arch_arr])
                r_cr_a = np.array([scal[a]["r_cr"] for a in arch_arr])
                f_nu_i = r_nu_a * F_fermi
                l_cr_iso_i = r_cr_a * L_gam_iso
                pj_edd_i = (1.5 * l_cr_iso_i / np.maximum(G_bulk**2, 1.0)) / np.maximum(L_Edd, 1e-99)
                if edd_cap:
                    cap = np.minimum(1.0, 1.0 / np.maximum(pj_edd_i, 1e-99))
                    f_nu_i *= cap
                    l_cr_iso_i *= cap
                    pj_edd_i *= cap
                f_tot = float(f_nu_i.sum())
                f_fsrq = float(f_nu_i[cls_arr == "FSRQ"].sum())
                f_bllac = float(f_nu_i[np.isin(cls_arr, ["LBL", "IBL", "HBL"])].sum())
                pct_samp = 100.0 * f_tot / F_IC_3NU_ALLSKY_ERG
                pct_pop = pct_samp * EXTRAP_FERMI_DEFAULT
                pct_fsrq_pop = 100.0 * f_fsrq / F_IC_3NU_ALLSKY_ERG * EXTRAP_FERMI_DEFAULT
                eps03 = float(l_cr_iso_i[z_arr <= 0.3].sum()) / V_03 * YR
                eps05 = float(l_cr_iso_i[z_arr <= 0.5].sum()) / V_05 * YR
                scen_rows_clean.append({
                    "scenario": scen_name + ("_EddCap" if edd_cap else ""),
                    "regime": reg, "f_had_GeV": f_h, "edd_cap": edd_cap,
                    "F_nu_all_sample": f_tot,
                    "F_nu_FSRQ_sample": f_fsrq, "F_nu_BLLac_sample": f_bllac,
                    "pct_IC_sample": pct_samp, "pct_IC_Fermi_x4": pct_pop,
                    "pct_IC_Fermi_x3": pct_samp * 3.0, "pct_IC_Fermi_x6": pct_samp * 6.0,
                    "pct_IC_FSRQ_x4": pct_fsrq_pop,
                    "median_Pj_LEdd": float(np.median(pj_edd_i)),
                    "frac_super_Edd": float(np.mean(pj_edd_i > 1.0)),
                    "sum_L_CR_iso_erg_s": float(l_cr_iso_i.sum()),
                    "eps_CR_z03_erg_Mpc3_yr": eps03, "eps_CR_z05_erg_Mpc3_yr": eps05,
                    "pass_ACT_5pct": bool(pct_pop <= 5.0),
                    "pass_2LAC_27pct": bool(pct_pop <= 27.0),
                    "pass_2LAC_50pct": bool(pct_pop <= 50.0),
                    "pass_Kouch_8pct": bool(pct_pop <= 8.0),
                    "reaches_MC25_60pct_FSRQ": bool(pct_fsrq_pop >= 60.0),
                })

    # Also test FLARE-state scaling vs Kouch+ (2026) <=8% optical-flare limit
    for reg in ["A_hybrid_pgBH", "C_opaque_core", "B_proton_synch"]:
        for f_h in ([0.1, 0.3, 1.0] if reg != "B_proton_synch" else [1.0]):
            scal_f = {a: interp_curve(df_sw, state_map[a + "_flare"], reg, f_h) for a in ("FSRQ", "LBL", "HBL")}
            # Do NOT silently substitute r_nu=0.0 when a flare archetype has 0 clean sub-runaway rows!
            missing_archs = [
                a for a in ("FSRQ", "LBL", "HBL")
                if len(df_sw[(df_sw["state_id"] == state_map[a + "_flare"]) & (df_sw["regime"] == reg) & (df_sw["f_had_GeV"] > 0)]) == 0
            ]
            if missing_archs:
                scen_rows_clean.append({
                    "scenario": f"S4_flare_duty5pct_x10_{reg}_MISSING_{'_'.join(missing_archs)}",
                    "regime": reg, "f_had_GeV": f_h, "edd_cap": False,
                    "F_nu_all_sample": np.nan, "F_nu_FSRQ_sample": np.nan, "F_nu_BLLac_sample": np.nan,
                    "pct_IC_sample": np.nan, "pct_IC_Fermi_x4": np.nan,
                    "pct_IC_Fermi_x3": np.nan, "pct_IC_Fermi_x6": np.nan, "pct_IC_FSRQ_x4": np.nan,
                    "median_Pj_LEdd": np.nan, "frac_super_Edd": np.nan,
                    "sum_L_CR_iso_erg_s": np.nan, "eps_CR_z03_erg_Mpc3_yr": np.nan, "eps_CR_z05_erg_Mpc3_yr": np.nan,
                    "pass_ACT_5pct": False, "pass_2LAC_27pct": False, "pass_2LAC_50pct": False,
                    "pass_Kouch_8pct": False, "reaches_MC25_60pct_FSRQ": False,
                })
                continue
            # Assume blazars spend duty_flare = 0.05 of time at 10x flare gamma-ray flux -> 0.5x time-avg F_gamma
            r_nu_a = np.array([scal_f[a]["r_nu"] for a in arch_arr])
            r_cr_a = np.array([scal_f[a]["r_cr"] for a in arch_arr])
            duty_x_amp = 0.05 * 10.0
            f_nu_i = duty_x_amp * r_nu_a * F_fermi
            l_cr_iso_i = duty_x_amp * r_cr_a * L_gam_iso
            f_tot = float(f_nu_i.sum())
            f_fsrq = float(f_nu_i[cls_arr == "FSRQ"].sum())
            pct_samp = 100.0 * f_tot / F_IC_3NU_ALLSKY_ERG
            pct_pop = pct_samp * EXTRAP_FERMI_DEFAULT
            tag_suf = "_XRAY_RULED_OUT_MU_COOLED" if reg == "B_proton_synch" else ""
            scen_rows_clean.append({
                "scenario": f"S4_flare_duty5pct_x10_{reg}{tag_suf}", "regime": reg,
                "f_had_GeV": f_h, "edd_cap": False,
                "F_nu_all_sample": f_tot,
                "F_nu_FSRQ_sample": f_fsrq,
                "F_nu_BLLac_sample": float(f_nu_i[np.isin(cls_arr, ["LBL", "IBL", "HBL"])].sum()),
                "pct_IC_sample": pct_samp, "pct_IC_Fermi_x4": pct_pop,
                "pct_IC_Fermi_x3": pct_samp * 3.0, "pct_IC_Fermi_x6": pct_samp * 6.0,
                "pct_IC_FSRQ_x4": 100.0 * f_fsrq / F_IC_3NU_ALLSKY_ERG * EXTRAP_FERMI_DEFAULT,
                "median_Pj_LEdd": np.nan, "frac_super_Edd": np.nan,
                "sum_L_CR_iso_erg_s": float(l_cr_iso_i.sum()),
                "eps_CR_z03_erg_Mpc3_yr": float(l_cr_iso_i[z_arr <= 0.3].sum()) / V_03 * YR,
                "eps_CR_z05_erg_Mpc3_yr": float(l_cr_iso_i[z_arr <= 0.5].sum()) / V_05 * YR,
                "pass_ACT_5pct": bool(pct_pop <= 5.0),
                "pass_2LAC_27pct": bool(pct_pop <= 27.0),
                "pass_2LAC_50pct": bool(pct_pop <= 50.0),
                "pass_Kouch_8pct": bool(pct_pop <= 8.0),
                "reaches_MC25_60pct_FSRQ": bool(100.0 * f_fsrq / F_IC_3NU_ALLSKY_ERG * EXTRAP_FERMI_DEFAULT >= 60.0),
            })

    df_scen = pd.DataFrame(scen_rows_clean)
    df_scen.to_csv(os.path.join(HERE, "pop_scenarios.csv"), index=False)

    # 3. Quantitative upper bounds on <f_had,GeV> and L_CR,esc per class!
    # Invert each class's neutrino contribution <= limit fraction (ACT 5%, 2LAC 27%, 2LAC 50%)
    bound_rows = []
    f_grid = np.linspace(0.0, 1.0, 4001)
    for cls_lbl, cls_mask, sid in [
        ("FSRQ_3C279ref", cls_arr == "FSRQ", "FSRQ_Q_3C279"),
        ("FSRQ_PKS2345ref", cls_arr == "FSRQ", "FSRQ_Q_PKS2345"),
        ("LBL_IBL", np.isin(cls_arr, ["LBL", "IBL"]), "LBL_Q_PKS0426"),
        ("HBL", cls_arr == "HBL", "HBL_Q_Mkn421"),
    ]:
        F_c = float(F_fermi[cls_mask].sum())
        L_c = float(L_gam_iso[cls_mask].sum())
        n_c = int(cls_mask.sum())
        for reg in ["A_hybrid_pgBH", "C_opaque_core", "B_proton_synch"]:
            if reg == "B_proton_synch":
                sc = interp_curve(df_sw, sid, reg, 1.0)
                pct_pop = 100.0 * (sc["r_nu"] * F_c) / F_IC_3NU_ALLSKY_ERG * EXTRAP_FERMI_DEFAULT
                bound_rows.append({
                    "class": cls_lbl, "n_sources": n_c, "regime": reg,
                    "max_subrunaway_f_had": 1.0,
                    "F_fermi_sum": F_c, "L_gam_iso_sum": L_c,
                    "r_nu_at_f1": sc["r_nu"], "r_cr_at_f1": sc["r_cr"],
                    "pct_IC_pop_at_f1": pct_pop,
                    "f_had_max_ACT_5pct": 1.0 if pct_pop <= 5.0 else 5.0 / pct_pop,
                    "f_had_max_2LAC_27pct": 1.0 if pct_pop <= 27.0 else 27.0 / pct_pop,
                    "f_had_max_2LAC_50pct": 1.0 if pct_pop <= 50.0 else 50.0 / pct_pop,
                    "censored_2LAC_50pct": False,
                    "L_CR_iso_max_2LAC_27pct": sc["r_cr"] * L_c * min(1.0, 27.0 / max(pct_pop, 1e-99)),
                    "L_CR_iso_max_ACT_5pct": sc["r_cr"] * L_c * min(1.0, 5.0 / max(pct_pop, 1e-99)),
                    "f_had_SED_max_3x": float([x["max_f_had_allowed_3x"] for x in sw_sum if x["state_id"] == sid and x["regime"] == reg][0]),
                    "f_had_SED_max_2s_conv": float([x["max_f_had_allowed_2s_conv"] for x in sw_sum if x["state_id"] == sid and x["regime"] == reg][0]),
                })
            else:
                g_sub = df_sw[(df_sw["state_id"] == sid) & (df_sw["regime"] == reg) & (df_sw["rat_GeV"] > 0.25) & (df_sw["rat_GeV"] < 4.0)]
                f_cap = float(g_sub["f_had_GeV"].max()) if len(g_sub) else 0.0
                fg = f_grid[f_grid <= f_cap + 1e-12]
                pcts = np.array([100.0 * (interp_curve(df_sw, sid, reg, fv)["r_nu"] * F_c) / F_IC_3NU_ALLSKY_ERG * EXTRAP_FERMI_DEFAULT for fv in fg])
                def fmax(lim):
                    ok = fg[pcts <= lim]
                    return float(ok.max()) if len(ok) else 0.0
                f5, f27, f50 = fmax(5.0), fmax(27.0), fmax(50.0)
                cens50 = bool(pcts[-1] <= 50.0 and f_cap < 0.99)
                sc27 = interp_curve(df_sw, sid, reg, f27)
                sc5 = interp_curve(df_sw, sid, reg, f5)
                sc1 = interp_curve(df_sw, sid, reg, f_cap)
                bound_rows.append({
                    "class": cls_lbl, "n_sources": n_c, "regime": reg,
                    "max_subrunaway_f_had": f_cap,
                    "F_fermi_sum": F_c, "L_gam_iso_sum": L_c,
                    "r_nu_at_f1": sc1["r_nu"], "r_cr_at_f1": sc1["r_cr"],
                    "pct_IC_pop_at_f1": float(pcts[-1]),
                    "f_had_max_ACT_5pct": f5,
                    "f_had_max_2LAC_27pct": f27,
                    "f_had_max_2LAC_50pct": f50,
                    "censored_2LAC_50pct": cens50,
                    "L_CR_iso_max_2LAC_27pct": sc27["r_cr"] * L_c,
                    "L_CR_iso_max_ACT_5pct": sc5["r_cr"] * L_c,
                    "f_had_SED_max_3x": float([x["max_f_had_allowed_3x"] for x in sw_sum if x["state_id"] == sid and x["regime"] == reg][0]),
                    "f_had_SED_max_2s_conv": float([x["max_f_had_allowed_2s_conv"] for x in sw_sum if x["state_id"] == sid and x["regime"] == reg][0]),
                })

    df_bounds = pd.DataFrame(bound_rows)
    df_bounds.to_csv(os.path.join(HERE, "pop_bounds_per_class.csv"), index=False)

    # 4. Overlapping-source comparison (Sasse & dos Anjos 2026 [4 blazars] + Rodrigues+ 2026 [PKS 0605-08])
    ov_rows = []
    for name, ref in [
        ("AP Librae", "Sasse & dos Anjos 2026 (arXiv:2609.10128)"),
        ("TXS 1700+685", "Sasse & dos Anjos 2026 (arXiv:2609.10128)"),
        ("PKS 2326-502", "Sasse & dos Anjos 2026 (arXiv:2609.10128)"),
        ("PKS 2345-16", "Sasse & dos Anjos 2026 (arXiv:2609.10128)"),
        ("PKS 0605-08", "Rodrigues+ 2026 (arXiv:2508.18345, KM3NeT cand.)"),
    ]:
        r = df_cat[df_cat["Association"] == name].iloc[0]
        L_gam = float(r["L_gam_iso"])
        L_p_com = float(r["Proton Luminosity Best Fit"])
        G = float(r["Bulk Lorentz Best Fit"])
        L_p_2s = 1.5 * G**2 * L_p_com
        L_nu_iso = float(4.0 * math.pi * r["d_L"]**2 * 3.0 * r["Muon Neutrino Flux Best Fit"])
        ov_rows.append({
            "source": name, "CGRABS": str(r["CGRABS Name"]), "class": str(r["Class"]),
            "z": float(r["Redshift"]), "reference": ref,
            "L_gam_iso_erg_s": L_gam, "L_nu_all_iso_R24": L_nu_iso,
            "L_nu_over_L_gam_R24": L_nu_iso / max(L_gam, 1e-99),
            "L_p_com_R24": L_p_com, "P_p_2s_R24": L_p_2s,
            "P_p_2s_over_LEdd_R24": L_p_2s / max(float(r["L_Edd"]), 1e-99),
            "E_nu_pk_PeV_R24": float(r["Neutrino Peak Energy Best Fit"]),
            "note": (
                "Sasse & dos Anjos (2026) reports optically thin 1e20 eV UHECR L_UHECR ~ 1e44-1e46 erg/s, "
                "no internal gg reprocessing." if "Sasse" in ref else
                "Rodrigues+ (2026) models extended jet reaching EeV protons (P_j ~ 0.45-0.90 L_Edd, ~1% L_Edd in protons) for >100 PeV KM3NeT neutrino."
            ),
        })
    pd.DataFrame(ov_rows).to_csv(os.path.join(HERE, "pop_overlap_comparison.csv"), index=False)

    print("\n=== POPULATION SCENARIOS (selected) ===")
    print(df_scen[["scenario", "f_had_GeV", "pct_IC_sample", "pct_IC_Fermi_x4", "pct_IC_FSRQ_x4", "frac_super_Edd", "pass_ACT_5pct", "pass_2LAC_27pct", "reaches_MC25_60pct_FSRQ"]].to_string(index=False))
    print("\n=== PER-CLASS BOUNDS ===")
    print(df_bounds[["class", "regime", "r_nu_at_f1", "pct_IC_pop_at_f1", "f_had_max_ACT_5pct", "f_had_max_2LAC_27pct", "f_had_max_2LAC_50pct", "f_had_SED_max_3x", "L_CR_iso_max_2LAC_27pct"]].to_string(index=False))


if __name__ == "__main__":
    main()
