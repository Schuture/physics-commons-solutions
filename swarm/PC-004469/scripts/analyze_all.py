#!/usr/bin/env python3
"""
Master quantitative analysis, statistical regression, original-vs-matched FSS audit,
IS-mask tradeoff analysis, localized-cluster linear-elastic subtraction FSS,
cluster-cluster spatial correlation audit, and publication-figure generator for PC-004469.
"""
import os, glob, json, math, struct
import numpy as np
import pandas as pd
from scipy.special import gamma as gamma_fn, gammainc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(BASE, "data")
PLOTS = os.path.join(BASE, "plots")
os.makedirs(PLOTS, exist_ok=True)


def load_set(prefix):
    res = {}
    for suf in ["summary", "Sk", "radial", "vanhove", "IS", "ISmask_scan", "elsub_Sk", "gcc", "coact", "sitecorr", "site_Sk"]:
        fn = f"{DATA}/{prefix}_{suf}.csv"
        if os.path.exists(fn):
            res[suf] = pd.read_csv(fn)
    return res


def row_at(df, T, tw=None, mask_id=0):
    sub = df[np.isclose(df["T"], T)]
    if len(sub) == 0:
        return None
    if tw is None:
        tw = sub["tw"].max()
    sub = sub[np.isclose(sub["tw"], tw) & (sub["mask_id"] == mask_id)]
    return sub.iloc[0] if len(sub) else None


def weighted_powerlaw(x, y, ye):
    """Weighted log-log fit ln y = a + b * ln x with propagated SE on exponent b."""
    x = np.asarray(x, dtype=float); y = np.asarray(y, dtype=float); ye = np.asarray(ye, dtype=float)
    m = (x > 0) & (y > 0) & (ye > 0) & np.isfinite(x) & np.isfinite(y) & np.isfinite(ye)
    if m.sum() < 2:
        return np.nan, np.nan, np.nan, np.nan
    lx = np.log(x[m]); ly = np.log(y[m]); sly = ye[m] / y[m]
    w = 1.0 / np.maximum(sly ** 2, 1e-12)
    W = np.sum(w); Wx = np.sum(w * lx); Wy = np.sum(w * ly)
    Wxx = np.sum(w * lx * lx); Wxy = np.sum(w * lx * ly)
    det = W * Wxx - Wx * Wx
    b = (W * Wxy - Wx * Wy) / det
    a = (Wxx * Wy - Wx * Wxy) / det
    b_se = np.sqrt(W / det)
    chi2 = np.sum(w * (ly - (a + b * lx)) ** 2)
    dof = max(1, int(m.sum()) - 2)
    return float(b), float(b_se), float(np.exp(a)), float(chi2 / dof)


def eshelby_tail_fraction(ratio):
    """Exact fraction of 3D Eshelby overlap deficit sitting at r > R, for ratio = R / r_halo."""
    G14 = gamma_fn(0.25)
    uR = np.asarray(ratio, dtype=float) ** (-4.0)
    return gammainc(0.25, uR) - (uR ** (-0.75) * (1.0 - np.exp(-uR))) / G14


def main():
    summary_out = {}

    # -------------------------------------------------------------------------
    # 1. Audit of ORIGINAL FSS datasets (Review Points 1 & 2)
    # -------------------------------------------------------------------------
    orig_sizes = [500, 1000, 2000, 4000, 8000]
    orig_fss = {}
    orig_audit = []
    for N in orig_sizes:
        pref = f"fss_ipl_Tg0070_N{N}"
        if os.path.exists(f"{DATA}/{pref}_summary.csv"):
            orig_fss[N] = load_set(pref)
            df = orig_fss[N]["summary"]; dis = orig_fss[N]["IS"]
            r0 = row_at(df, 0.0001, mask_id=0)
            r3 = row_at(df, 0.0001, mask_id=3)
            r4 = row_at(df, 0.0001, mask_id=4)
            isc = dis[np.isclose(dis["T"], 0.0001)].iloc[0]
            orig_audit.append({
                "N": int(N), "N_act": int(N // 2), "tw": float(r0["tw"]), "u_parent": float(r0["u_parent"]),
                "fdef": float(r0["fdef"]),
                "Nkept_m3": float(r3["Nkept"]), "kept_pct_m3": float(100.0 * r3["Nkept"] / (N / 2.0)),
                "Nkept_m4": float(r4["Nkept"]), "kept_pct_m4": float(100.0 * r4["Nkept"] / (N / 2.0)),
                "chi_qT_m0": float(r0["chi_qT_tot"]), "chi_qT_m0_se": float(r0["chi_qT_tot_se"]),
                "chi_qT_m3": float(r3["chi_qT_tot"]), "chi_qT_m3_se": float(r3["chi_qT_tot_se"]),
                "chi_qT_m4": float(r4["chi_qT_tot"]), "chi_qT_m4_se": float(r4["chi_qT_tot_se"]),
                "ismask_chi_qT": float(isc["ismask_chi_qT"]), "ismask_chi_qT_se": float(isc["ismask_chi_qT_se"]),
                "ismask_Nkept": float(isc["ismask_Nkept"]), "ismask_kept_pct": float(100.0 * isc["ismask_Nkept"] / (N / 2.0)),
                "ismask_to_unmask_ratio": float(isc["ismask_chi_qT"] / r0["chi_qT_tot"]),
                "vib_chi_qT": float(isc["vib_chi_qT"]), "vib_chi_qT_se": float(isc["vib_chi_qT_se"]),
                "PAB_diff": float(isc["PAB_diff"]),
            })
    summary_out["original_fss_audit"] = orig_audit

    # -------------------------------------------------------------------------
    # 2. NEW STRICTLY MATCHED-PROTOCOL IPL12 FSS (eq=1000, harv=400, tw=40, Nc=6)
    # -------------------------------------------------------------------------
    fss = {}
    for N in orig_sizes:
        pref = f"fss_matched_ipl_Tg0070_N{N}"
        if os.path.exists(f"{DATA}/{pref}_summary.csv"):
            fss[N] = load_set(pref)
    print(f"Loaded MATCHED-PROTOCOL FSS sizes: {sorted(fss.keys())}")

    fss_rows = []
    for N in sorted(fss.keys()):
        df = fss[N]["summary"]; dis = fss[N]["IS"]; sk = fss[N]["Sk"]
        esk = fss[N].get("elsub_Sk")
        ssk = fss[N].get("site_Sk")
        scorr = fss[N].get("sitecorr")
        r0_c = row_at(df, 0.0001, mask_id=0)
        r1_c = row_at(df, 0.0001, mask_id=1)
        r3_c = row_at(df, 0.0001, mask_id=3)
        r4_c = row_at(df, 0.0001, mask_id=4)
        r0_1m = row_at(df, 0.001, mask_id=0)
        r3_1m = row_at(df, 0.001, mask_id=3)
        r4_1m = row_at(df, 0.001, mask_id=4)
        r0_h = row_at(df, 0.03, mask_id=0)
        r3_h = row_at(df, 0.03, mask_id=3)
        is_c = dis[np.isclose(dis["T"], 0.0001)].iloc[0]

        tw_c = r0_c["tw"]; tw_h = r0_h["tw"]
        sk_c = sk[np.isclose(sk["T"], 0.0001) & np.isclose(sk["tw"], tw_c)].sort_values("k").iloc[0]
        sk_h = sk[np.isclose(sk["T"], 0.03) & np.isclose(sk["tw"], tw_h)].sort_values("k").iloc[0]
        esk_c = esk[np.isclose(esk["T"], 0.0001)].sort_values("k").iloc[0] if esk is not None and len(esk) else None
        ssk_c = ssk[np.isclose(ssk["T"], 0.0001)].sort_values("k").iloc[0] if ssk is not None and len(ssk) else None
        c_lg_rho, c_lg_se, c_lg_pairs = np.nan, np.nan, 0.0
        if scorr is not None and len(scorr):
            scl = scorr[np.isclose(scorr["T"], 0.0001) & (scorr["R_mid"] > 4.0)]
            if len(scl) and scl["site_pairs"].sum() > 0:
                w = scl["site_pairs"].values
                c_lg_pairs = float(w.sum())
                c_lg_rho = float(np.sum(scl["C_site_rho"].values * w) / w.sum())
                c_lg_se = float(np.sqrt(np.sum((scl["C_site_rho_se"].values * w) ** 2)) / w.sum())

        # Excess ratios relative to high-T simple-glass harmonic acoustic-phonon baseline (T=0.03)
        R_el = is_c["elsub_chi_qT"] / r0_h["chi_qT_tot"]
        R_el_se = R_el * np.hypot(is_c["elsub_chi_qT_se"] / max(is_c["elsub_chi_qT"], 1e-9),
                                  r0_h["chi_qT_tot_se"] / max(r0_h["chi_qT_tot"], 1e-9))
        R_el40 = is_c["elsub_P40_chi_qT"] / r0_h["chi_qT_tot"]
        R_el40_se = R_el40 * np.hypot(is_c["elsub_P40_chi_qT_se"] / max(is_c["elsub_P40_chi_qT"], 1e-9),
                                      r0_h["chi_qT_tot_se"] / max(r0_h["chi_qT_tot"], 1e-9))
        R_vib = is_c["vib_chi_qT"] / r0_h["chi_qT_tot"]
        R_vib_se = R_vib * np.hypot(is_c["vib_chi_qT_se"] / max(is_c["vib_chi_qT"], 1e-9),
                                    r0_h["chi_qT_tot_se"] / max(r0_h["chi_qT_tot"], 1e-9))
        R_Sk_el = (esk_c["Sk_elsub"] / sk_h["Sq_m0"]) if esk_c is not None else np.nan
        R_Sk_el_se = (R_Sk_el * np.hypot(esk_c["Sk_elsub_se"] / max(esk_c["Sk_elsub"], 1e-9),
                                         sk_h["Sq_m0_se"] / max(sk_h["Sq_m0"], 1e-9))) if esk_c is not None else np.nan

        rec = {
            "N": int(N), "N_act": int(N // 2), "L": float(r0_c["L"]), "tw": float(tw_c),
            "u_parent": float(r0_c["u_parent"]), "Fs_parent": float(r0_c["Fs_parent"]),
            "Fs_incage": float(r0_c["Fs_incage"]), "Fs_harvest": float(r0_c["Fs_harvest"]),
            "Delta_1e4": float(r0_c["Delta"]), "dAB_m0": float(r0_c["dAB"]),
            "chi_qT_m0": float(r0_c["chi_qT_tot"]), "chi_qT_m0_se": float(r0_c["chi_qT_tot_se"]),
            "chi_qT_m1": float(r1_c["chi_qT_tot"]), "chi_qT_m1_se": float(r1_c["chi_qT_tot_se"]),
            "chi_qT_m3": float(r3_c["chi_qT_tot"]), "chi_qT_m3_se": float(r3_c["chi_qT_tot_se"]),
            "chi_qT_m4": float(r4_c["chi_qT_tot"]), "chi_qT_m4_se": float(r4_c["chi_qT_tot_se"]),
            "Nkept_m3": float(r3_c["Nkept"]), "kept_pct_m3": float(100.0 * r3_c["Nkept"] / (N / 2.0)),
            "Nkept_m4": float(r4_c["Nkept"]), "kept_pct_m4": float(100.0 * r4_c["Nkept"] / (N / 2.0)),
            "chi_d_m0": float(r0_c["chi_d_tot"]), "chi_d_m0_se": float(r0_c["chi_d_tot_se"]),
            "chi_qT_T1e3_m0": float(r0_1m["chi_qT_tot"]) if r0_1m is not None else np.nan,
            "chi_qT_T1e3_m3": float(r3_1m["chi_qT_tot"]) if r3_1m is not None else np.nan,
            "chi_qT_T1e3_m3_se": float(r3_1m["chi_qT_tot_se"]) if r3_1m is not None else np.nan,
            "kept_pct_T1e3_m3": float(100.0 * r3_1m["Nkept"] / (N / 2.0)) if r3_1m is not None else np.nan,
            "chi_harm_T003": float(r0_h["chi_qT_tot"]), "chi_harm_T003_se": float(r0_h["chi_qT_tot_se"]),
            "ismask_chi_qT": float(is_c["ismask_chi_qT"]), "ismask_chi_qT_se": float(is_c["ismask_chi_qT_se"]),
            "ismask_Nkept": float(is_c["ismask_Nkept"]), "ismask_kept_pct": float(100.0 * is_c["ismask_Nkept"] / (N / 2.0)),
            "vib_dAB": float(is_c["vib_dAB"]),
            "vib_chi_qT": float(is_c["vib_chi_qT"]), "vib_chi_qT_se": float(is_c["vib_chi_qT_se"]),
            "fire_maxF": float(is_c["fire_maxF"]), "fire_conv_frac": float(is_c["fire_conv_frac"]),
            "elsub_chi_qT": float(is_c["elsub_chi_qT"]), "elsub_chi_qT_se": float(is_c["elsub_chi_qT_se"]),
            "elsub_chi_qT_th": float(is_c["elsub_chi_qT_th"]), "elsub_chi_qT_dis": float(is_c["elsub_chi_qT_dis"]),
            "elsub_chi_d": float(is_c["elsub_chi_d"]), "elsub_chi_d_se": float(is_c["elsub_chi_d_se"]),
            "elsub_dAB": float(is_c["elsub_dAB"]),
            "elsub_Nkept": float(is_c["elsub_Nkept"]), "elsub_kept_pct": float(100.0 * is_c["elsub_Nkept"] / (N / 2.0)),
            "elsub_raw_dIS": float(is_c["elsub_raw_dIS"]), "elsub_res_dIS": float(is_c["elsub_res_dIS"]),
            "elsub_R2_mean": float(is_c["elsub_R2_mean"]), "elsub_R2_med": float(is_c["elsub_R2_med"]),
            "elsub_P15_chi_qT": float(is_c["elsub_P15_chi_qT"]), "elsub_P15_chi_qT_se": float(is_c["elsub_P15_chi_qT_se"]),
            "elsub_P40_chi_qT": float(is_c["elsub_P40_chi_qT"]), "elsub_P40_chi_qT_se": float(is_c["elsub_P40_chi_qT_se"]),
            "R_elsub": float(R_el), "R_elsub_se": float(R_el_se),
            "R_elsub_P40": float(R_el40), "R_elsub_P40_se": float(R_el40_se),
            "R_vib": float(R_vib), "R_vib_se": float(R_vib_se),
            "k_min": float(sk_c["k"]),
            "Sq_kmin_m0": float(sk_c["Sq_m0"]), "Sq_kmin_m0_se": float(sk_c["Sq_m0_se"]),
            "Sq_kmin_T003": float(sk_h["Sq_m0"]), "Sq_kmin_T003_se": float(sk_h["Sq_m0_se"]),
            "Sk_elsub_kmin": float(esk_c["Sk_elsub"]) if esk_c is not None else np.nan,
            "Sk_elsub_kmin_se": float(esk_c["Sk_elsub_se"]) if esk_c is not None else np.nan,
            "Scc_kmin": float(esk_c["Scc"]) if esk_c is not None else np.nan,
            "Scc_kmin_se": float(esk_c["Scc_se"]) if esk_c is not None else np.nan,
            "R_Sk_el": float(R_Sk_el), "R_Sk_el_se": float(R_Sk_el_se),
            "frac_same_IS": float(is_c["frac_same_IS"]),
            "frac_loc_IS": float(is_c["frac_loc_IS"]),
            "frac_ext_IS": float(is_c["frac_ext_IS"]),
            "PAB_diff": float(is_c["PAB_diff"]),
            "Mloc_mean": float(is_c["Mloc_mean"]),
            "rho_clus": float(is_c["Mloc_mean"] / N),
            "Mext_P25_mean": float(is_c["Mext_P25_mean"]),
            "fext_clus_P25": float(is_c["fext_clus_P25"]),
            "fext_clus_P15": float(is_c["fext_clus_P15"]),
            "fext_clus_P40": float(is_c["fext_clus_P40"]),
            "clus_sz_mean": float(is_c["clus_sz_mean"]), "clus_sz_max": float(is_c["clus_sz_max"]),
            "clus_P_mean": float(is_c["clus_P_mean"]), "clus_P_max": float(is_c["clus_P_max"]),
            "clus_Rg_mean": float(is_c["clus_Rg_mean"]),
            "Fano_in": float(is_c["Fano_in"]), "Fano_tot": float(is_c["Fano_tot"]),
            "Fano_in_se": float(is_c["Fano_in_se"]) if "Fano_in_se" in is_c else np.nan,
            "Fano_tot_se": float(is_c["Fano_tot_se"]) if "Fano_tot_se" in is_c else np.nan,
            "sym_nsites": float(is_c["sym_nsites"]) if "sym_nsites" in is_c else np.nan,
            "sym_M_mean": float(is_c["sym_M_mean"]) if "sym_M_mean" in is_c else np.nan,
            "chi_site_th": float(is_c["chi_site_th"]) if "chi_site_th" in is_c else np.nan,
            "chi_site_th_se": float(is_c["chi_site_th_se"]) if "chi_site_th_se" in is_c else np.nan,
            "chi_site_w": float(is_c["chi_site_w"]) if "chi_site_w" in is_c else np.nan,
            "chi_site_w_se": float(is_c["chi_site_w_se"]) if "chi_site_w_se" in is_c else np.nan,
            "dchi_site_short": float(is_c["dchi_site_short"]) if "dchi_site_short" in is_c else np.nan,
            "dchi_site_short_se": float(is_c["dchi_site_short_se"]) if "dchi_site_short_se" in is_c else np.nan,
            "dchi_site_long": float(is_c["dchi_site_long"]) if "dchi_site_long" in is_c else np.nan,
            "dchi_site_long_se": float(is_c["dchi_site_long_se"]) if "dchi_site_long_se" in is_c else np.nan,
            "fnl_M_rms": float(is_c["fnl_M_rms"]) if "fnl_M_rms" in is_c else np.nan,
            "fnl_far_rms": float(is_c["fnl_far_rms"]) if "fnl_far_rms" in is_c else np.nan,
            "S_site_kmin": float(ssk_c["S_site"]) if ssk_c is not None else np.nan,
            "S_site_kmin_se": float(ssk_c["S_site_se"]) if ssk_c is not None else np.nan,
            "C_site_rho_long": c_lg_rho, "C_site_rho_long_se": c_lg_se, "C_site_long_pairs": c_lg_pairs,
        }
        fss_rows.append(rec)

    fss_df = pd.DataFrame(fss_rows)
    summary_out["matched_fss_table"] = fss_rows

    print("\n================ MATCHED-PROTOCOL FSS AT T = 0.0001 (eq=1000, harv=400, tw=40, Nc=6) ================")
    for r in fss_rows:
        print(f"N={r['N']:4d} u={r['u_parent']:.5f} maxF={r['fire_maxF']:.1e}({100*r['fire_conv_frac']:.0f}%) | "
              f"unmask={r['chi_qT_m0']:5.1f}±{r['chi_qT_m0_se']:4.1f} ismask={r['ismask_chi_qT']:5.1f}({r['ismask_kept_pct']:4.1f}%) "
              f"m4={r['chi_qT_m4']:4.1f}({r['kept_pct_m4']:4.1f}%) | "
              f"elsub={r['elsub_chi_qT']:4.2f}±{r['elsub_chi_qT_se']:4.2f}({r['elsub_kept_pct']:4.1f}% R2={100*r['elsub_R2_med']:5.2f}%) "
              f"vib={r['vib_chi_qT']:4.2f}±{r['vib_chi_qT_se']:4.2f} harm={r['chi_harm_T003']:4.2f}±{r['chi_harm_T003_se']:4.2f} "
              f"R_el={r['R_elsub']:.3f}±{r['R_elsub_se']:.3f} | Mloc={r['Mloc_mean']:.2f} clusP={r['clus_P_mean']:.2f}(max {r['clus_P_max']:.1f}) Fano_in={r['Fano_in']:.2f}")

    # Weighted power-law FSS regressions on matched-protocol dataset
    if len(fss_df) >= 3:
        Ns = fss_df["N"].values.astype(float)
        Ls = fss_df["L"].values.astype(float)
        b_Rel, se_Rel, _, c2_Rel = weighted_powerlaw(Ns, fss_df["R_elsub"], fss_df["R_elsub_se"])
        b_Rel40, se_Rel40, _, c2_Rel40 = weighted_powerlaw(Ns, fss_df["R_elsub_P40"], fss_df["R_elsub_P40_se"])
        b_el,  se_el,  _, c2_el  = weighted_powerlaw(Ns, fss_df["elsub_chi_qT"], fss_df["elsub_chi_qT_se"])
        b_el40, se_el40, _, c2_el40 = weighted_powerlaw(Ns, fss_df["elsub_P40_chi_qT"], fss_df["elsub_P40_chi_qT_se"])
        b_elL, se_elL, _, _      = weighted_powerlaw(Ls, fss_df["elsub_P40_chi_qT"], fss_df["elsub_P40_chi_qT_se"])
        b_ed,  se_ed,  _, c2_ed  = weighted_powerlaw(Ns, fss_df["elsub_chi_d"], fss_df["elsub_chi_d_se"])
        b_Rv,  se_Rv,  _, c2_Rv  = weighted_powerlaw(Ns, fss_df["R_vib"], fss_df["R_vib_se"])
        b_hmL, se_hmL, _, _      = weighted_powerlaw(Ls, fss_df["chi_harm_T003"], fss_df["chi_harm_T003_se"])
        b_cd0, se_cd0, _, _      = weighted_powerlaw(Ns, fss_df["chi_d_m0"], fss_df["chi_d_m0_se"])
        b_Sk,  se_Sk,  _, c2_Sk  = weighted_powerlaw(Ns, fss_df["R_Sk_el"], fss_df["R_Sk_el_se"])
        b_1m3, se_1m3, _, _      = weighted_powerlaw(Ns, fss_df["chi_qT_T1e3_m3"], fss_df["chi_qT_T1e3_m3_se"])
        b_fin, se_fin, _, c2_fin = weighted_powerlaw(Ns, fss_df["Fano_in"], fss_df["Fano_in_se"])
        b_cs,  se_cs,  _, c2_cs  = weighted_powerlaw(Ns, fss_df["chi_site_th"], fss_df["chi_site_th_se"])
        b_csw, se_csw, _, c2_csw = weighted_powerlaw(Ns, fss_df["chi_site_w"], fss_df["chi_site_w_se"])
        b_ssk, se_ssk, _, c2_ssk = weighted_powerlaw(Ns, fss_df["S_site_kmin"], fss_df["S_site_kmin_se"])
        b_scc, se_scc, _, c2_scc = weighted_powerlaw(Ns, fss_df["Scc_kmin"], fss_df["Scc_kmin_se"])
        pm = fss_df["frac_same_IS"].values > 0
        rho_act_est = float(np.sum(-np.log(fss_df["frac_same_IS"].values[pm]) * Ns[pm]) / np.sum(Ns[pm] ** 2)) if pm.any() else np.nan

        summary_out["matched_fss_fits"] = {
            "sizes": [int(x) for x in Ns],
            "R_elsub_vs_N_exponent": b_Rel, "R_elsub_vs_N_se": se_Rel, "R_elsub_95ub": b_Rel + 1.96 * se_Rel, "R_elsub_chi2dof": c2_Rel,
            "R_elsub_P40_vs_N_exponent": b_Rel40, "R_elsub_P40_vs_N_se": se_Rel40, "R_elsub_P40_95ub": b_Rel40 + 1.96 * se_Rel40, "R_elsub_P40_chi2dof": c2_Rel40,
            "elsub_chi_qT_vs_N_exponent": b_el, "elsub_chi_qT_vs_N_se": se_el, "elsub_chi_qT_95ub": b_el + 1.96 * se_el, "elsub_chi2dof": c2_el,
            "elsub_P40_chi_qT_vs_N_exponent": b_el40, "elsub_P40_chi_qT_vs_N_se": se_el40, "elsub_P40_95ub": b_el40 + 1.96 * se_el40, "elsub_P40_chi2dof": c2_el40,
            "elsub_chi_qT_vs_L_exponent": b_elL, "elsub_chi_qT_vs_L_se": se_elL,
            "elsub_chi_d_vs_N_exponent": b_ed, "elsub_chi_d_vs_N_se": se_ed, "elsub_chi_d_95ub": b_ed + 1.96 * se_ed,
            "R_vib_vs_N_exponent": b_Rv, "R_vib_vs_N_se": se_Rv, "R_vib_95ub": b_Rv + 1.96 * se_Rv, "R_vib_chi2dof": c2_Rv,
            "harm_chi_vs_L_exponent": b_hmL, "harm_chi_vs_L_se": se_hmL,
            "chi_d_m0_vs_N_exponent": b_cd0, "chi_d_m0_vs_N_se": se_cd0, "chi_d_m0_95ub": b_cd0 + 1.96 * se_cd0,
            "R_Sk_el_vs_N_exponent": b_Sk, "R_Sk_el_vs_N_se": se_Sk, "R_Sk_el_95ub": b_Sk + 1.96 * se_Sk, "R_Sk_el_chi2dof": c2_Sk,
            "chi_qT_T1e3_m3_vs_N_exponent": b_1m3, "chi_qT_T1e3_m3_vs_N_se": se_1m3,
            "Fano_in_vs_N_exponent": b_fin, "Fano_in_vs_N_se": se_fin, "Fano_in_95ub": b_fin + 1.96 * se_fin, "Fano_in_chi2dof": c2_fin,
            "chi_site_th_vs_N_exponent": b_cs, "chi_site_th_vs_N_se": se_cs, "chi_site_th_95ub": b_cs + 1.96 * se_cs, "chi_site_th_chi2dof": c2_cs,
            "chi_site_w_vs_N_exponent": b_csw, "chi_site_w_vs_N_se": se_csw, "chi_site_w_95ub": b_csw + 1.96 * se_csw, "chi_site_w_chi2dof": c2_csw,
            "S_site_kmin_vs_N_exponent": b_ssk, "S_site_kmin_vs_N_se": se_ssk, "S_site_kmin_95ub": b_ssk + 1.96 * se_ssk, "S_site_kmin_chi2dof": c2_ssk,
            "Scc_kmin_vs_N_exponent": b_scc, "Scc_kmin_vs_N_se": se_scc, "Scc_kmin_95ub": b_scc + 1.96 * se_scc, "Scc_kmin_chi2dof": c2_scc,
            "poisson_rho_act_per_particle": rho_act_est,
        }
        print(f"\n  Matched-Protocol FSS Fits (N={summary_out['matched_fss_fits']['sizes']}):")
        print(f"    R_elsub(P<=40) = chi_el(P<=40)/chi_harm : ~ N^({b_Rel40:+.4f} ± {se_Rel40:.4f}), 95% UB={b_Rel40+1.96*se_Rel40:+.4f}, chi2/dof={c2_Rel40:.2f}")
        print(f"    chi_elsub(P<=40, 1e-4)                  : ~ N^({b_el40:+.4f} ± {se_el40:.4f}), 95% UB={b_el40+1.96*se_el40:+.4f}, chi2/dof={c2_el40:.2f}")
        print(f"    R_elsub(P<=25) = chi_el(P<=25)/chi_harm : ~ N^({b_Rel:+.4f} ± {se_Rel:.4f}), 95% UB={b_Rel+1.96*se_Rel:+.4f}, chi2/dof={c2_Rel:.2f}")
        print(f"    R_vib   = chi_vib(1e-4)/chi_harm(0.03)  : ~ N^({b_Rv:+.4f} ± {se_Rv:.4f}), 95% UB={b_Rv+1.96*se_Rv:+.4f}, chi2/dof={c2_Rv:.2f}")
        print(f"    R_Sk_el = Sk_elsub(kmin)/Sk_harm(kmin)  : ~ N^({b_Sk:+.4f} ± {se_Sk:.4f}), 95% UB={b_Sk+1.96*se_Sk:+.4f}")
        print(f"    chi_site_th (localized-cluster overlap) : ~ N^({b_cs:+.4f} ± {se_cs:.4f}), 95% UB={b_cs+1.96*se_cs:+.4f}, chi2/dof={c2_cs:.2f}")
        print(f"    chi_site_w  (disp-weighted site overlap): ~ N^({b_csw:+.4f} ± {se_csw:.4f}), 95% UB={b_csw+1.96*se_csw:+.4f}, chi2/dof={c2_csw:.2f}")
        print(f"    Fano_in     (within-parent cluster var) : ~ N^({b_fin:+.4f} ± {se_fin:.4f}), 95% UB={b_fin+1.96*se_fin:+.4f}, chi2/dof={c2_fin:.2f}")
        print(f"    S_site(kmin) (cluster-flip S(k_min))    : ~ N^({b_ssk:+.4f} ± {se_ssk:.4f}), 95% UB={b_ssk+1.96*se_ssk:+.4f}, chi2/dof={c2_ssk:.2f}")
        print(f"    chi_qT(T=1e-3, r=2.5, 60-75% kept)      : ~ N^({b_1m3:+.4f} ± {se_1m3:.4f})")

    # -------------------------------------------------------------------------
    # 3. Matched-Protocol WCA phi=0.85 Positive Control + Auxiliary Datasets
    # -------------------------------------------------------------------------
    wca_matched = {}
    for N in [500, 1000, 2000]:
        pref = f"ctrl_wca085_matched_N{N}"
        if os.path.exists(f"{DATA}/{pref}_summary.csv"):
            ds = load_set(pref)
            df, dis = ds["summary"], ds["IS"]
            Tmin = df["T"].min(); twm = df["tw"].max()
            r0 = row_at(df, Tmin, twm, 0); r1 = row_at(df, Tmin, twm, 1)
            isc = dis[np.isclose(dis["T"], Tmin)].iloc[0]
            wca_matched[N] = {
                "N": N, "tw": float(twm), "u_parent": float(r0["u_parent"]),
                "chi_qT_m0": float(r0["chi_qT_tot"]), "chi_qT_m0_se": float(r0["chi_qT_tot_se"]),
                "chi_qT_m1": float(r1["chi_qT_tot"]), "chi_qT_m1_se": float(r1["chi_qT_tot_se"]),
                "ismask_chi_qT": float(isc["ismask_chi_qT"]), "ismask_Nkept": float(isc["ismask_Nkept"]),
                "vib_chi_qT": float(isc["vib_chi_qT"]), "vib_chi_qT_se": float(isc["vib_chi_qT_se"]),
                "elsub_chi_qT": float(isc["elsub_chi_qT"]), "elsub_chi_qT_se": float(isc["elsub_chi_qT_se"]),
                "elsub_Nkept": float(isc["elsub_Nkept"]), "elsub_kept_pct": float(100.0 * isc["elsub_Nkept"] / (N / 2.0)),
                "elsub_R2_med": float(isc["elsub_R2_med"]), "elsub_R2_mean": float(isc["elsub_R2_mean"]),
                "elsub_P15_chi_qT": float(isc["elsub_P15_chi_qT"]), "elsub_P15_chi_qT_se": float(isc["elsub_P15_chi_qT_se"]),
                "elsub_P40_chi_qT": float(isc["elsub_P40_chi_qT"]), "elsub_P40_chi_qT_se": float(isc["elsub_P40_chi_qT_se"]),
                "Mloc_mean": float(isc["Mloc_mean"]), "Mext_P25_mean": float(isc["Mext_P25_mean"]),
                "fext_clus_P25": float(isc["fext_clus_P25"]), "fext_clus_P15": float(isc["fext_clus_P15"]),
                "fext_clus_P40": float(isc["fext_clus_P40"]),
                "clus_P_mean": float(isc["clus_P_mean"]), "clus_P_max": float(isc["clus_P_max"]),
                "PAB_diff": float(isc["PAB_diff"]), "fire_conv_frac": float(isc["fire_conv_frac"]),
            }
            w = wca_matched[N]
            print(f"WCA085_matched N={N:4d} tw={w['tw']:.0f} | unmask={w['chi_qT_m0']:5.1f}±{w['chi_qT_m0_se']:4.1f} "
                  f"| elsub={w['elsub_chi_qT']:5.1f}±{w['elsub_chi_qT_se']:4.1f}({w['elsub_kept_pct']:4.1f}% R2_med={100*w['elsub_R2_med']:5.1f}%) "
                  f"| vib={w['vib_chi_qT']:5.1f}±{w['vib_chi_qT_se']:4.1f} | fext(P>25)={w['fext_clus_P25']:.3f} clus_Pmax={w['clus_P_max']:.1f} PAB={w['PAB_diff']:.1f}")
    summary_out["wca_matched_control"] = wca_matched

    # Also store IS-mask scan table at N=1000 (and all matched sizes)
    scan_tables = {}
    for N, ds in fss.items():
        if "ISmask_scan" in ds:
            sc = ds["ISmask_scan"]
            scan_tables[str(N)] = sc[np.isclose(sc["T"], 0.0001)].to_dict(orient="records")
    summary_out["ismask_scan"] = scan_tables

    # Store cluster-correlation summaries (g_cc, S_cc, coact)
    clus_corr = {}
    for N, ds in fss.items():
        cc = {}
        if "gcc" in ds:
            g = ds["gcc"]
            g2 = g[(g["r_mid"] >= 2.0) & (g["r_mid"] <= min(8.0, 0.48 * fss[N]["summary"]["L"].iloc[0]))]
            cc["gcc_r_ge_2_mean"] = float(g2["gcc_num"].sum() / max(g2["gcc_den"].sum(), 1e-12)) if len(g2) else np.nan
            cc["gcc_pairs_ge_2"] = float(g2["gcc_num"].sum()) if len(g2) else 0.0
        if "elsub_Sk" in ds:
            es = ds["elsub_Sk"]
            es_low = es[es["k"] <= 2.5]
            cc["Scc_kmin"] = float(es.sort_values("k").iloc[0]["Scc"])
            cc["Scc_kmin_se"] = float(es.sort_values("k").iloc[0]["Scc_se"])
            cc["Scc_lowk_mean"] = float(es_low["Scc"].mean()) if len(es_low) else np.nan
        if "coact" in ds and len(ds["coact"]):
            co = ds["coact"]
            tot_p = co["coact_pairs"].sum()
            cc["coact_total_site_pairs"] = float(tot_p)
            cc["coact_rho_mean"] = float(np.sum(co["coact_rho"] * co["coact_pairs"]) / tot_p) if tot_p > 0 else np.nan
            cc["coact_rho2_mean"] = float(np.sum(co["coact_rho2"] * co["coact_pairs"]) / tot_p) if tot_p > 0 else np.nan
            cc["coact_null_rho2"] = float(co["null_rho2"].iloc[0])
            cc["coact_mean_nsites"] = float(co["mean_nsites"].iloc[0])
        clus_corr[str(N)] = cc
    summary_out["cluster_correlations"] = clus_corr

    # Auxiliary datasets (aging, deeper Tg, dense WCA, N=500 convergence, original WCA 800-tw aging)
    extra_keys = [
        "ctrl_wca085_N500", "ctrl_wca085_N1000", "ctrl_wca085_N2000",
        "ctrl_wca110_N1000", "aging_ipl_Tg0070_T00001_N1000", "deep_ipl_Tg0062_N1000",
        "conv_ipl_direct_N500", "conv_ipl_dt0005_N500", "conv_ipl_berendsen_N500",
    ]
    extra_summary = {}
    for key in extra_keys:
        if not os.path.exists(f"{DATA}/{key}_summary.csv"):
            continue
        ds = load_set(key); df, dis, sk = ds["summary"], ds["IS"], ds["Sk"]
        Tmin = df["T"].min(); twmax = df["tw"].max()
        r0 = row_at(df, Tmin, twmax, 0); r1 = row_at(df, Tmin, twmax, 1)
        r3 = row_at(df, Tmin, twmax, 3); r4 = row_at(df, Tmin, twmax, 4)
        isc = dis[np.isclose(dis["T"], Tmin)].iloc[0]
        tw_vals = sorted(df[np.isclose(df["T"], Tmin)]["tw"].unique())
        tw_trace = []
        for tw in tw_vals:
            a0 = row_at(df, Tmin, tw, 0); a1 = row_at(df, Tmin, tw, 1)
            a3 = row_at(df, Tmin, tw, 3); a4 = row_at(df, Tmin, tw, 4)
            tw_trace.append({
                "tw": float(tw), "Delta": float(a0["Delta"]), "dAB": float(a0["dAB"]),
                "chi_d_m0": float(a0["chi_d_tot"]), "chi_d_m1": float(a1["chi_d_tot"]),
                "chi_qT_m0": float(a0["chi_qT_tot"]), "chi_qT_m0_se": float(a0["chi_qT_tot_se"]),
                "chi_qT_m1": float(a1["chi_qT_tot"]), "chi_qT_m1_se": float(a1["chi_qT_tot_se"]),
                "chi_qT_m3": float(a3["chi_qT_tot"]), "chi_qT_m3_se": float(a3["chi_qT_tot_se"]),
                "chi_qT_m4": float(a4["chi_qT_tot"]), "chi_qT_m4_se": float(a4["chi_qT_tot_se"]),
            })
        extra_summary[key] = {
            "N": int(r0["N"]), "Tg": float(r0["Tg"]), "T": float(Tmin), "tw_max": float(twmax),
            "u_parent": float(r0["u_parent"]), "Fs_parent": float(r0["Fs_parent"]),
            "chi_d_m0": float(r0["chi_d_tot"]), "chi_d_m0_se": float(r0["chi_d_tot_se"]),
            "chi_qT_m0": float(r0["chi_qT_tot"]), "chi_qT_m0_se": float(r0["chi_qT_tot_se"]),
            "chi_qT_m1": float(r1["chi_qT_tot"]), "chi_qT_m3": float(r3["chi_qT_tot"]), "chi_qT_m3_se": float(r3["chi_qT_tot_se"]),
            "chi_qT_m4": float(r4["chi_qT_tot"]), "chi_qT_m4_se": float(r4["chi_qT_tot_se"]),
            "ismask_chi_qT": float(isc["ismask_chi_qT"]), "ismask_chi_qT_se": float(isc["ismask_chi_qT_se"]),
            "ismask_Nkept": float(isc["ismask_Nkept"]),
            "vib_chi_qT": float(isc["vib_chi_qT"]), "vib_chi_qT_se": float(isc["vib_chi_qT_se"]),
            "frac_same_IS": float(isc["frac_same_IS"]), "frac_loc_IS": float(isc["frac_loc_IS"]),
            "frac_ext_IS": float(isc["frac_ext_IS"]), "PAB_diff": float(isc["PAB_diff"]),
            "tw_trace": tw_trace,
        }
    summary_out["controls"] = extra_summary

    with open(f"{DATA}/master_analysis.json", "w") as f:
        json.dump(summary_out, f, indent=2)
    print(f"\nSaved {DATA}/master_analysis.json")

    # =========================================================================
    # Generate 5 Publication-Quality Figures
    # =========================================================================
    plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.25})

    # --- Figure 1: Eshelby-Halo Mechanism, 1/R Far-Field Tail, and IS-Mask Tradeoff ---
    fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.7))
    # Panel (a): 5-T cooling scan (original 5-T N=1000) + matched N=1000 ismask & elsub & vib
    ax = axes[0]
    if 1000 in orig_fss:
        df1k = orig_fss[1000]["summary"]
        sub = df1k[np.isclose(df1k["tw"], df1k["tw"].max())]
        for mid, lbl, fmt, col in [
            (0, "Unmasked ($m=0$)", "o-", "C3"),
            (1, "Thermal core ($r=0$)", "s--", "C1"),
            (3, "Thermal halo ($r=2.5\\sigma$)", "D-", "C0"),
            (4, "Thermal halo ($r=3.5\\sigma$, over-masked)", "v:", "C2"),
        ]:
            g = sub[sub["mask_id"] == mid].sort_values("T")
            ax.errorbar(g["T"], g["chi_qT_tot"], yerr=g["chi_qT_tot_se"], fmt=fmt, color=col, label=lbl, capsize=3, ms=4.5)
    if 1000 in fss:
        r1k = [r for r in fss_rows if r["N"] == 1000][0]
        ax.errorbar([1e-4], [r1k["ismask_chi_qT"]], yerr=[r1k["ismask_chi_qT_se"]], fmt="^", color="purple", ms=8, capsize=3, zorder=9, label="IS-core mask ($d>0.05, r=2.5$)")
        ax.errorbar([1e-4], [r1k["elsub_chi_qT"]], yerr=[r1k["elsub_chi_qT_se"]], fmt="*", color="black", ms=12, capsize=3, zorder=10, label="Cluster elastic-sub ($\\chi_{\\rm el\\text{-}sub}$)")
    Ts_g = np.array([1e-4, 4e-3])
    ax.plot(Ts_g, 180.0 * (Ts_g / 1e-4) ** (-0.75), ":", color="gray", lw=1.6, label="Eshelby halo $\\propto T^{-3/4}$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Quench temperature $T$"); ax.set_ylabel("Overlap susceptibility $\\chi_{q_T}$")
    ax.set_title("(a) IPL12 ($N=1000$): Eshelby $T^{-3/4}$ blowup & removal")
    ax.legend(fontsize=6.8, loc="upper right")

    # Panel (b): IS displacement radial profile vs 3D Eshelby r^-4 (matched IPL12 vs WCA phi=0.85)
    ax = axes[1]
    for N, col, mk in [(500, "C0", "o"), (1000, "C1", "s"), (2000, "C2", "^"), (4000, "C3", "D")]:
        if N not in fss: continue
        rad = fss[N]["radial"]
        rs = rad[np.isclose(rad["T"], 0.0001)]
        m = (rs["r_mid"] >= 0.8) & (rs["r_mid"] <= 5.5) & (rs["d2_IS_mean"] > 0)
        ax.plot(rs.loc[m, "r_mid"], rs.loc[m, "d2_IS_mean"], mk + "-", color=col, ms=3.5, alpha=0.8, label=f"IPL12 $N={N}$")
    if os.path.exists(f"{DATA}/ctrl_wca085_matched_N1000_radial.csv"):
        rw = pd.read_csv(f"{DATA}/ctrl_wca085_matched_N1000_radial.csv")
        rs = rw[np.isclose(rw["T"], rw["T"].min())]
        m = (rs["r_mid"] >= 0.8) & (rs["r_mid"] <= 4.5) & (rs["d2_IS_mean"] > 0)
        ax.plot(rs.loc[m, "r_mid"], rs.loc[m, "d2_IS_mean"], "x--", color="black", lw=2, ms=6, label="WCA $\\phi=0.85$ (near jamming)")
    rr = np.linspace(1.0, 4.5, 50)
    ax.plot(rr, 0.015 * rr ** (-4.0), "k:", lw=1.8, label="3D Eshelby dipole $\\propto r^{-4}$")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("Distance $r/\\sigma$ from IS defect core"); ax.set_ylabel("$\\langle |\\delta\\mathbf{r}_i^{\\rm IS}|^2 \\rangle(r)$")
    ax.set_title("(b) IS radial profile: localized $r^{-4}$ vs flat jamming")
    ax.legend(fontsize=7.3, loc="lower left")

    # Panel (c): IS-mask (d_cut, r_excl) tradeoff at N=1000 vs elsub (answers Review Point 2!)
    ax = axes[2]
    if 1000 in fss and "ISmask_scan" in fss[1000]:
        sc = fss[1000]["ISmask_scan"]
        sc = sc[np.isclose(sc["T"], 0.0001)]
        for dc, col, mk in [(0.10, "C4", "s"), (0.05, "purple", "^"), (0.03, "C0", "D"), (0.02, "C1", "o"), (0.01, "C2", "v")]:
            g = sc[np.isclose(sc["d_cut"], dc) & (sc["valid_pair_frac"] >= 0.80)].sort_values("r_excl")
            if len(g) == 0: continue
            ax.errorbar(100.0 * g["Nkept"] / 500.0, g["chi_qT"], yerr=g["chi_qT_se"], fmt=mk + "-", color=col, capsize=2.5, ms=5,
                        label=f"IS-mask $d_{{\\rm cut}}={dc:g}\\sigma$")
        r1k = [r for r in fss_rows if r["N"] == 1000][0]
        ax.errorbar([r1k["elsub_kept_pct"]], [r1k["elsub_chi_qT"]], yerr=[r1k["elsub_chi_qT_se"]], fmt="*", color="black", ms=14, zorder=10,
                    label=f"Elastic-sub ({r1k['elsub_kept_pct']:.0f}% kept)")
        ax.axhline(r1k["chi_harm_T003"], color="gray", ls="--", lw=1.3, label=f"Harmonic $T=0.03$ ({r1k['chi_harm_T003']:.1f})")
    ax.set_yscale("log"); ax.set_xlim(20, 104)
    ax.set_xlabel("Retained active particles $N_{\\rm kept} / (N/2)$ (%)")
    ax.set_ylabel("Overlap susceptibility $\\chi_{q_T}$ ($T=10^{-4}$)")
    ax.set_title("(c) Geometric-mask tradeoff ($1/R$ tail) vs elastic subtraction")
    ax.legend(fontsize=6.9, loc="lower left")
    fig.tight_layout()
    fig.savefig(f"{PLOTS}/fig1_eshelby_mechanism.png", dpi=180)
    plt.close(fig)

    # --- Figure 2: Matched-Protocol FSS + Excess Ratio + Particle Retention ---
    if len(fss_df) >= 3:
        fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.7))
        Ns = fss_df["N"].values

        ax = axes[0]
        ax.errorbar(Ns, fss_df["chi_qT_m0"], yerr=fss_df["chi_qT_m0_se"], fmt="o-", color="C3", capsize=3, label="Unmasked $\\chi_{q_T}$ ($T=10^{-4}$)")
        ax.errorbar(Ns, fss_df["ismask_chi_qT"], yerr=fss_df["ismask_chi_qT_se"], fmt="^-", color="purple", capsize=3, label="IS-core mask ($d>0.05, r=2.5$)")
        ax.errorbar(Ns, fss_df["chi_qT_m4"], yerr=fss_df["chi_qT_m4_se"], fmt="v:", color="C2", capsize=3, label="Thermal $r=3.5\\sigma$ (over-masked)")
        ax.errorbar(Ns, fss_df["elsub_P40_chi_qT"], yerr=fss_df["elsub_P40_chi_qT_se"], fmt="*-", color="black", ms=10, lw=2.0, capsize=3, label="Cluster elastic-sub ($P_{\\max}=40$)")
        ax.errorbar(Ns, fss_df["vib_chi_qT"], yerr=fss_df["vib_chi_qT_se"], fmt="D--", color="C0", ms=4.5, capsize=3, label="Intra-basin $\\chi_{\\rm vib}$ (full IS sub)")
        ax.errorbar(Ns, fss_df["chi_harm_T003"], yerr=fss_df["chi_harm_T003_se"], fmt="s--", color="gray", capsize=3, label="Harmonic baseline ($T=0.03$)")
        ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(2.0, 700)
        ax.set_xlabel("System size $N$"); ax.set_ylabel("Overlap susceptibility $\\chi_{q_T}$")
        ax.set_title("(a) Matched-protocol FSS ($t_w=40$, fixed $u_{\\rm parent}$)")
        ax.legend(fontsize=6.8, loc="center left", bbox_to_anchor=(0.01, 0.50))

        ax = axes[1]
        fit = summary_out["matched_fss_fits"]
        ax.errorbar(Ns, fss_df["R_elsub_P40"], yerr=fss_df["R_elsub_P40_se"], fmt="*-", color="black", ms=10, lw=2.0, capsize=3,
                    label=f"$R_{{\\rm el-sub}}^{{P\\leq 40}}$ (slope {fit['R_elsub_P40_vs_N_exponent']:+.3f}±{fit['R_elsub_P40_vs_N_se']:.3f})")
        ax.errorbar(Ns, fss_df["R_vib"], yerr=fss_df["R_vib_se"], fmt="D--", color="C0", ms=5, capsize=3,
                    label=f"$R_{{\\rm vib}}$ (slope {fit['R_vib_vs_N_exponent']:+.3f}±{fit['R_vib_vs_N_se']:.3f})")
        ax.errorbar(Ns, fss_df["R_Sk_el"], yerr=fss_df["R_Sk_el_se"], fmt="s:", color="C2", ms=5, capsize=3,
                    label=f"$S_{{\\rm el-sub}}(k_{{\\min}})/S_{{\\rm harm}}$ ({fit['R_Sk_el_vs_N_exponent']:+.3f}±{fit['R_Sk_el_vs_N_se']:.3f})")
        ax.axhline(1.0, color="gray", ls="--", lw=1.2)
        ax.plot(Ns, (Ns / Ns[0]) ** 0.67, "r:", lw=1.7, label="3D critical scaling ref. $\\propto N^{2/3}$")
        ax.set_xscale("log"); ax.set_ylim(0.4, 3.6)
        ax.set_xlabel("System size $N$"); ax.set_ylabel("Ratio over $T=0.03$ harmonic floor")
        ax.set_title("(b) Matrix elastic-sub & intra-basin ratios (harmonic floor)")
        ax.legend(fontsize=7.0, loc="upper left")

        ax = axes[2]
        ax.plot(Ns, fss_df["elsub_kept_pct"], "*-", color="black", ms=10, lw=2.0, label="Cluster elastic-sub (1-hop boundary)")
        ax.plot(Ns, fss_df["ismask_kept_pct"], "^--", color="purple", ms=6, label="IS-core mask ($d>0.05, r=2.5$, leaves tail)")
        ax.plot(Ns, fss_df["kept_pct_m4"], "v:", color="C2", ms=6, label="Matched thermal $r=3.5\\sigma$")
        if orig_audit:
            oa_N = [x["N"] for x in orig_audit]; oa_p = [x["kept_pct_m4"] for x in orig_audit]
            ax.plot(oa_N, oa_p, "x--", color="C3", ms=7, label="Original thermal $r=3.5\\sigma$ (65%→8%)")
        ax.set_xscale("log"); ax.set_ylim(0, 105)
        ax.set_xlabel("System size $N$"); ax.set_ylabel("Retained active particles $N_{\\rm kept}/(N/2)$ (%)")
        ax.set_title("(c) Active particle retention across system size")
        ax.legend(fontsize=7.1, loc="lower left")
        fig.tight_layout()
        fig.savefig(f"{PLOTS}/fig2_finite_size_scaling.png", dpi=180)
        plt.close(fig)

    # --- Figure 3: Structure Factor S_qT(k): Unmasked vs Cluster Elastic-Subtracted ---
    if len(fss) >= 3:
        fig, axes = plt.subplots(1, 2, figsize=(11.8, 4.6))
        colors = {500: "C0", 1000: "C1", 2000: "C2", 4000: "C3", 8000: "C4"}
        for N in sorted(fss.keys()):
            sk = fss[N]["Sk"]; esk = fss[N]["elsub_Sk"]
            tw_c = fss[N]["summary"][np.isclose(fss[N]["summary"]["T"], 0.0001)]["tw"].max()
            g = sk[np.isclose(sk["T"], 0.0001) & np.isclose(sk["tw"], tw_c)].sort_values("k")
            g = g[g["k"] <= 4.0]
            axes[0].errorbar(g["k"], g["Sq_m0"], yerr=g["Sq_m0_se"], fmt="o-", color=colors[N], ms=4, capsize=2, label=f"$N={N}$")
            ge = esk[np.isclose(esk["T"], 0.0001)].sort_values("k")
            ge = ge[ge["k"] <= 4.0]
            axes[1].errorbar(ge["k"], ge["Sk_elsub"], yerr=ge["Sk_elsub_se"], fmt="*-", color=colors[N], ms=5, capsize=2, label=f"$N={N}$ ($T=10^{{-4}}$)")
            if N == max(fss.keys()):
                tw_h = fss[N]["summary"][np.isclose(fss[N]["summary"]["T"], 0.03)]["tw"].max()
                gh = sk[np.isclose(sk["T"], 0.03) & np.isclose(sk["tw"], tw_h)].sort_values("k")
                gh = gh[gh["k"] <= 4.0]
                axes[1].plot(gh["k"], gh["Sq_m0"], "k--", lw=2.0, label=f"$N={N}$ harmonic $T=0.03$")
        axes[0].set_yscale("log"); axes[0].set_xlabel("Wavevector $k\\sigma$"); axes[0].set_ylabel("$S_{q_T}(k)$ (unmasked)")
        axes[0].set_title("(a) Unmasked $S_{q_T}(k)$: Eshelby $k\\to 0$ rise")
        axes[0].legend(fontsize=8)
        axes[1].set_xlabel("Wavevector $k\\sigma$"); axes[1].set_ylabel("$S_{q_T}^{\\rm el\\text{-}sub}(k)$ (localized-cluster elastic-sub)")
        axes[1].set_title("(b) Cluster elastic-sub $S_{q_T}(k)$: matches $T=0.03$ phonon floor")
        axes[1].legend(fontsize=8)
        fig.tight_layout()
        fig.savefig(f"{PLOTS}/fig3_structure_factor_Sk.png", dpi=180)
        plt.close(fig)

    # --- Figure 4: Positive Control (WCA phi=0.85 matched) vs IPL12 & Aging ---
    fig, axes = plt.subplots(1, 2, figsize=(12.4, 4.7))
    ax = axes[0]
    for key, lbl, fmt, col in [
        ("ctrl_wca085_N500", "WCA $\\phi=0.85$ $N=500$ unmasked", "o--", "C3"),
        ("ctrl_wca085_N1000", "WCA $\\phi=0.85$ $N=1000$ unmasked", "s-", "C3"),
        ("ctrl_wca085_N1000", "WCA $\\phi=0.85$ $N=1000$ core-masked", "^-", "C1"),
        ("aging_ipl_Tg0070_T00001_N1000", "IPL12 $N=1000$ unmasked $\\chi_\\Delta$", "D-", "C0"),
        ("aging_ipl_Tg0070_T00001_N1000", "IPL12 $N=1000$ halo $r=2.5\\sigma$", "v-", "C2"),
    ]:
        if key not in extra_summary: continue
        tr = extra_summary[key]["tw_trace"]
        tws = [t["tw"] for t in tr]
        if "core-masked" in lbl:
            ys = [t["chi_qT_m1"] for t in tr]; ye = [t["chi_qT_m1_se"] for t in tr]
        elif "chi_\\Delta" in lbl:
            ys = [t["chi_d_m0"] for t in tr]; ye = [0.0 for _ in tr]
        elif "r=2.5" in lbl:
            ys = [t["chi_qT_m3"] for t in tr]; ye = [t["chi_qT_m3_se"] for t in tr]
        else:
            ys = [t["chi_qT_m0"] for t in tr]; ye = [t["chi_qT_m0_se"] for t in tr]
        ax.errorbar(tws, ys, yerr=ye if any(ye) else None, fmt=fmt, color=col, capsize=3, label=lbl)
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_ylim(4.0, 120.0)
    ax.set_xlabel("Waiting time $t_w$"); ax.set_ylabel("Susceptibility $\\chi(t_w)$")
    ax.set_title("(a) Aging: WCA $\\phi=0.85$ positive control vs IPL12 $\\rho=1$")
    ax.legend(fontsize=7.3, loc="lower right")

    ax = axes[1]
    bar_labels, el_vals, el_ses, r2_vals, fext_vals = [], [], [], [], []
    for N in sorted(fss.keys()):
        r = [x for x in fss_rows if x["N"] == N][0]
        bar_labels.append(f"IPL12\n$N={N}$")
        el_vals.append(r["elsub_P40_chi_qT"]); el_ses.append(r["elsub_P40_chi_qT_se"])
        r2_vals.append(100.0 * r["elsub_R2_med"]); fext_vals.append(100.0 * r["fext_clus_P40"])
    for N in sorted(wca_matched.keys()):
        w = wca_matched[N]
        bar_labels.append(f"WCA 0.85\n$N={N}$")
        el_vals.append(w["elsub_P40_chi_qT"]); el_ses.append(w["elsub_P40_chi_qT_se"])
        r2_vals.append(100.0 * w["elsub_R2_med"]); fext_vals.append(100.0 * w["fext_clus_P40"])
    if bar_labels:
        xs = np.arange(len(bar_labels))
        ax.bar(xs - 0.25, el_vals, yerr=el_ses, width=0.25, color="C0", capsize=2.5, label="$\\chi_{q_T}^{\\rm el-sub}$ ($P_{\\max}=40$)")
        ax2 = ax.twinx()
        ax2.bar(xs, r2_vals, width=0.25, color="C2", alpha=0.85, label="Linear-elastic $R^2_{\\rm med}$ (%)")
        ax2.bar(xs + 0.25, fext_vals, width=0.25, color="C3", alpha=0.85, label="Pairs w/ extended clus $P>40$ (%)")
        ax.set_xticks(xs); ax.set_xticklabels(bar_labels, fontsize=7.5)
        ax.set_ylabel("Cluster elastic-sub $\\chi_{q_T}^{\\rm el-sub}$", color="C0")
        ax2.set_ylabel("Elastic $R^2_{\\rm med}$ / Extended pairs (%)", color="C3")
        ax2.set_ylim(0, 112)
        ax.set_title("(b) Identical pipeline ($P_{\\max}=40$): IPL12 vs WCA $\\phi=0.85$")
        h1, l1 = ax.get_legend_handles_labels(); h2, l2 = ax2.get_legend_handles_labels()
        ax.legend(h1 + h2, l1 + l2, fontsize=6.8, loc="upper left")
    fig.tight_layout()
    fig.savefig(f"{PLOTS}/fig4_positive_control_and_aging.png", dpi=180)
    plt.close(fig)

    # --- Figure 5: Individual Cluster Scaling & Cluster-Cluster Spatial Correlations (Point 3) ---
    if len(fss_df) >= 3:
        fig, axes = plt.subplots(1, 3, figsize=(16.0, 4.7))
        Ns = fss_df["N"].values

        # Panel (a): Total P_AB vs M_loc vs individual cluster P(C_alpha) (IPL12 vs WCA)
        ax = axes[0]
        ax.plot(Ns, fss_df["PAB_diff"], "o-", color="C3", lw=1.8, label="IPL12 total pair $P_{AB}$ ($\\propto N$)")
        ax.plot(Ns, fss_df["Mloc_mean"], "s--", color="C1", lw=1.6, label="IPL12 cluster count $\\langle M_{\\rm loc}\\rangle$ ($\\propto N$)")
        ax.plot(Ns, fss_df["clus_P_mean"], "*-", color="black", ms=9, lw=2.0, label="IPL12 single-cluster $\\langle P(\\mathcal{C}_\\alpha)\\rangle$")
        ax.plot(Ns, fss_df["clus_P_max"], "^:", color="C0", ms=6, label="IPL12 max single-cluster $P_{\\max}^{\\rm obs}$")
        if wca_matched:
            wN = sorted(wca_matched.keys())
            ax.plot(wN, [wca_matched[k]["clus_P_max"] for k in wN], "D-", color="purple", ms=6, lw=1.8, label="WCA $\\phi=0.85$ max single-cluster $P$")
        ax.axhline(40.0, color="gray", ls="--", lw=1.2, label="Fixed $N$-indep. cutoff $P_{\\max}=40$")
        ax.axhline(25.0, color="gray", ls=":", lw=1.0, label="Tighter cutoff $P_{\\max}=25$")
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlabel("System size $N$"); ax.set_ylabel("Participation ratio / Cluster count")
        ax.set_title("(a) $P_{AB}\\propto N$ from $\\langle M_{\\rm loc}\\rangle\\propto N$; clusters stay $O(2)$")
        ax.legend(fontsize=6.8, loc="upper left")

        # Panel (b): Cluster-centroid spatial pair correlation g_cc(r)
        ax = axes[1]
        colors = {500: "C0", 1000: "C1", 2000: "C2", 4000: "C3", 8000: "C4"}
        for N in sorted(fss.keys()):
            if N < 1000 or "gcc" not in fss[N]: continue
            g = fss[N]["gcc"]
            g = g[g["gcc_den"] >= 1.0]
            if len(g) == 0: continue
            rowN = fss_df.loc[fss_df["N"] == N].iloc[0]
            fano_val = rowN["Fano_in"]; fano_se = rowN["Fano_in_se"]
            lbl = f"IPL12 $N={N}$ ($F_{{\\rm in}}={fano_val:.2f}\\pm{fano_se:.2f}$)" if np.isfinite(fano_se) else f"IPL12 $N={N}$ ($F_{{\\rm in}}={fano_val:.2f}$)"
            ax.plot(g["r_mid"], g["gcc"], "o-", color=colors[N], ms=4.5, lw=1.5, label=lbl)
        ax.axhline(1.0, color="black", ls="--", lw=1.4, label="Uncorrelated Poisson ($g_{\\rm cc}=1$)")
        ax.axvline(1.6, color="gray", ls=":", lw=1.2, label="Link cutoff $r_{\\rm link}=1.6\\sigma$")
        ax.set_ylim(0.0, 2.2); ax.set_xlim(0.0, 9.5)
        ax.set_xlabel("Cluster-centroid separation $r/\\sigma$"); ax.set_ylabel("Cluster pair correlation $g_{\\rm cc}(r)$")
        ax.set_title("(b) Localized cluster centroids show no long-range clustering")
        ax.legend(fontsize=7.0, loc="lower right")

        # Panel (c): Clone-symmetric, zero-bias pair co-activation C_site(R)
        ax = axes[2]
        plotted_sym = False
        for N in sorted(fss.keys()):
            if N < 1000 or "sitecorr" not in fss[N] or len(fss[N]["sitecorr"]) == 0: continue
            sc = fss[N]["sitecorr"]
            sc = sc[sc["site_pairs"] >= 5]
            if len(sc) == 0: continue
            plotted_sym = True
            ax.errorbar(sc["R_mid"], sc["C_site_rho"], yerr=sc["C_site_rho_se"], fmt="o-", color=colors[N],
                        ms=5, lw=1.5, capsize=2.5, label=f"IPL12 $N={N}$")
        if plotted_sym:
            ax.axhline(0.0, color="black", ls="--", lw=1.4, label="Exact independent-TLS null ($C_{\\rm site}=0$)")
            ax.axvline(4.0, color="gray", ls=":", lw=1.2, label="Short/long split $R_0=4\\sigma$")
            ax.set_ylim(-0.20, 0.70); ax.set_xlim(1.8, 9.8)
            ax.set_xlabel("Defect-site separation $R/\\sigma$ (clone-symmetric)")
            ax.set_ylabel("Pair co-activation correlation $C_{\\rm site}(R)$")
            ax.set_title("(c) Clone-symmetric $C_{\\rm site}(R)$: short-range only ($R\\lesssim 3.5\\sigma$)")
            ax.legend(fontsize=7.2, loc="upper right")
        fig.tight_layout()
        fig.savefig(f"{PLOTS}/fig5_cluster_correlations.png", dpi=180)
        plt.close(fig)

    # --- Figure 6: Localized-Cluster Overlap Susceptibility, S_site(k), and Synthetic Benchmark ---
    bench_path = f"{DATA}/cluster_correlation_benchmark.json"
    bench = json.load(open(bench_path)) if os.path.exists(bench_path) else None
    if len(fss_df) >= 3 and fss_df["chi_site_th"].notna().all():
        fig, axes = plt.subplots(1, 3, figsize=(16.2, 4.7))
        Ns = fss_df["N"].values
        fit = summary_out["matched_fss_fits"]
        colors = {500: "C0", 1000: "C1", 2000: "C2", 4000: "C3", 8000: "C4"}

        # Panel (a): FSS of chi_site_th, chi_site_w, dchi_site_long, Fano_in
        ax = axes[0]
        ax.errorbar(Ns, fss_df["chi_site_th"], yerr=fss_df["chi_site_th_se"], fmt="o-", color="black", lw=2.0, ms=6, capsize=3,
                    label=f"$\\chi_{{\\rm site}}^{{\\rm th}}$ (slope {fit['chi_site_th_vs_N_exponent']:+.3f}±{fit['chi_site_th_vs_N_se']:.3f})")
        ax.errorbar(Ns, fss_df["chi_site_w"], yerr=fss_df["chi_site_w_se"], fmt="s--", color="C0", lw=1.6, ms=5.5, capsize=3,
                    label=f"$\\chi_{{\\rm site}}^{{(w)}}$ (slope {fit['chi_site_w_vs_N_exponent']:+.3f}±{fit['chi_site_w_vs_N_se']:.3f})")
        ax.errorbar(Ns, fss_df["Fano_in"], yerr=fss_df["Fano_in_se"], fmt="D:", color="C2", lw=1.6, ms=5, capsize=3,
                    label=f"$F_{{\\rm in}}$ (slope {fit['Fano_in_vs_N_exponent']:+.3f}±{fit['Fano_in_vs_N_se']:.3f})")
        ax.errorbar(Ns, 1.0 + fss_df["dchi_site_long"], yerr=fss_df["dchi_site_long_se"], fmt="^-", color="C1", lw=1.5, ms=5.5, capsize=3,
                    label="$1 + \\Delta\\chi_{\\rm site}^{\\rm long}(R>4\\sigma)$")
        ax.axhline(1.0, color="gray", ls="--", lw=1.2, label="Exact independent-TLS null ($\\chi_{\\rm site}=1$)")
        ax.plot(Ns, 1.0 * (Ns / Ns[0]) ** 0.67, "r:", lw=1.6, label="3D critical ref. $\\propto N^{2/3}$")
        ax.set_xscale("log"); ax.set_ylim(0.3, 4.5)
        ax.set_xlabel("System size $N$"); ax.set_ylabel("Cluster-flip susceptibility / Fano factor")
        ax.set_title("(a) Localized-cluster flip correlations stay flat across $N$")
        ax.legend(fontsize=6.7, loc="upper left")

        # Panel (b): Cluster-flip overlap structure factor S_site(k)
        ax = axes[1]
        for N in sorted(fss.keys()):
            if "site_Sk" not in fss[N]: continue
            ss = fss[N]["site_Sk"]
            ss = ss[np.isclose(ss["T"], 0.0001) & (ss["k"] <= 4.0)].sort_values("k")
            ax.errorbar(ss["k"], ss["S_site"], yerr=ss["S_site_se"], fmt="o-", color=colors[N], ms=4, capsize=2, label=f"$N={N}$")
        ax.axhline(1.0, color="black", ls="--", lw=1.4, label="Exact independent-TLS null ($S_{\\rm site}=1$)")
        ax.set_ylim(0.4, 2.2)
        ax.set_xlabel("Wavevector $k\\sigma$"); ax.set_ylabel("Cluster-flip structure factor $S_{\\rm site}(k)$")
        ax.set_title("(b) $S_{\\rm site}(k)$ shows no $k\\to 0$ collective divergence")
        ax.legend(fontsize=7.3, loc="upper right")

        # Panel (c): Synthetic force-balanced correlated vs independent localized-defect benchmark
        ax = axes[2]
        if bench and "synthetic_cluster_benchmark" in bench:
            syn = bench["synthetic_cluster_benchmark"]
            regs = ["independent_D1", "domains_D2", "coherent_ferro_D4", "coherent_spinglass_D4"]
            rlbls = ["Indep.\n($D=1$)", "Paired\n($D=2$)", "Coherent\nferro ($D=4$)", "Spin-glass\nfrust. ($D=4$)"]
            xs = np.arange(len(regs))
            w = 0.25
            v_el = [syn[r]["chi_elsub_tot"] for r in regs]
            v_cs = [syn[r]["chi_site_th"] for r in regs]
            v_fn = [syn[r]["Fano_in"] for r in regs]
            b1 = ax.bar(xs - w, v_el, width=w, color="gray", alpha=0.85, label="$\\chi_{q_T}^{\\rm el-sub}$ (blind)")
            b2 = ax.bar(xs,     v_cs, width=w, color="C0",   alpha=0.92, label="$\\chi_{\\rm site}^{\\rm th}$ (responsive)")
            b3 = ax.bar(xs + w, v_fn, width=w, color="C2",   alpha=0.92, label="$F_{\\rm in}$ (responsive)")
            for bars in (b1, b2, b3):
                for bar in bars:
                    h = bar.get_height()
                    ax.text(bar.get_x() + bar.get_width() / 2.0, h + 0.10, f"{h:.2f}", ha="center", va="bottom", fontsize=6.5)
            ax.axhline(1.0, color="black", ls="--", lw=1.0)
            ax.set_xticks(xs); ax.set_xticklabels(rlbls, fontsize=8)
            ax.set_ylabel("Susceptibility / Fano factor")
            ax.set_ylim(0, 7.3)
            ax.set_title("(c) Force-balanced $K=4$ defect benchmark ($N=1000$)")
            ax.legend(fontsize=7.3, loc="upper left")
        fig.tight_layout()
        fig.savefig(f"{PLOTS}/fig6_cluster_overlap_and_benchmark.png", dpi=180)
        plt.close(fig)

    print(f"Saved figures to {PLOTS}/")


if __name__ == "__main__":
    main()
