#!/usr/bin/env python3
"""
Aggregate and analyze all PC-003160 DNS results:
  - Pillar B Suite A: Wave-Action 3D EBM-RMHD
      * Round-1 runs (64^3, 64^3 dt/2, 128x128x64, 128^3, plus balanced/supercrit/weak/exp_break/nonwkb)
      * Revised higher-resolution hyper-k^8 runs with exact Mallet+15 two-point local-field-line
        distributions P(tau_A^pm), P(tau_nl^pm), P(chi^pm) and scale-local shell diagnostics:
          - rmhd_imb_128x64_p8 (a=1.8, 3.0, 4.0)
          - rmhd_imb_256x64_p8 (upsampled from a=1.8 -> 2.5, 3.2, 4.0)
          - rmhd_hom_bal_128x64_p8 (balanced homogeneous Mallet+15 reference)
          - rmhd_supercrit_64_p8 (super-critical relaxation with separate tau_A/tau_nl & Mallet+15)
  - Pillar B Suite B: 3D Compressible EBM-MHD (64^3, 64^3 dt/2, 96^3, 128^3, balanced, 3-comp mix)

Writes compact summary JSON + key CSVs into the submission directory.
"""
import json
import math
import os
import shutil
import numpy as np
import pandas as pd

SUB_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.abspath(os.path.join(SUB_DIR, ".."))
SEARCH_DIRS = [
    SUB_DIR,
    os.path.join(REPO_ROOT, ".tmp", "runs"),
    os.path.join(REPO_ROOT, ".tmp", "cmhd_runs"),
    os.path.join(REPO_ROOT, ".tmp", "PC-003160"),
]


def find_file(fname):
    for d in SEARCH_DIRS:
        p = os.path.join(d, fname)
        if os.path.exists(p):
            return p
    return None


def pdf_ks_distance(df_pdf, val_col, v1, v2, pdf_col, grid_col, excl=1):
    s1 = df_pdf[(np.isclose(df_pdf[val_col], v1, rtol=1e-3)) & (df_pdf["exclude_kz0"] == excl)].sort_values(grid_col)
    s2 = df_pdf[(np.isclose(df_pdf[val_col], v2, rtol=1e-3)) & (df_pdf["exclude_kz0"] == excl)].sort_values(grid_col)
    if len(s1) == 0 or len(s2) == 0 or pdf_col not in df_pdf.columns:
        return None
    p1 = s1[pdf_col].values; p2 = s2[pdf_col].values
    if p1.sum() <= 0 or p2.sum() <= 0:
        return None
    c1 = np.cumsum(p1) / p1.sum()
    c2 = np.cumsum(p2) / p2.sum()
    return float(np.max(np.abs(c1 - c2)))


def pdf_pairwise_ks(df_pdf, val_col, vals, labels, pdf_col, grid_col, excl=1):
    """Compute endpoint KS, all-pair maximum KS (with achieving scale pair), and median pairwise KS."""
    if pdf_col not in df_pdf.columns or len(vals) < 2:
        return None
    cdfs = []
    for v in vals:
        s = df_pdf[(np.isclose(df_pdf[val_col], v, rtol=1e-3)) & (df_pdf["exclude_kz0"] == excl)].sort_values(grid_col)
        if len(s) == 0:
            return None
        p = s[pdf_col].values
        if p.sum() <= 0:
            return None
        cdfs.append(np.cumsum(p) / p.sum())
    n = len(cdfs)
    M = np.zeros((n, n))
    for i in range(n):
        for j in range(i + 1, n):
            d = float(np.max(np.abs(cdfs[i] - cdfs[j])))
            M[i, j] = M[j, i] = d
    tri = M[np.triu_indices(n, 1)]
    ij = np.unravel_index(np.argmax(M), M.shape)
    return {
        "endpoint": round(float(M[0, -1]), 4),
        "max_pair": round(float(M[ij]), 4),
        "max_pair_scales": [round(float(labels[ij[0]]), 3), round(float(labels[ij[1]]), 3)],
        "med_pair": round(float(np.median(tri)), 4),
    }


def summarize_rmhd_run(prefix, snap_tag="a4.00"):
    ts_p = find_file(f"{prefix}_ts.csv")
    cb_p = find_file(f"{prefix}_cb_{snap_tag}.csv")
    pdf_p = find_file(f"{prefix}_pdf_{snap_tag}.csv")
    sp_p = find_file(f"{prefix}_spec_{snap_tag}.csv")
    coh_p = find_file(f"{prefix}_coherence.csv")
    m15_p = find_file(f"{prefix}_m15_{snap_tag}.csv")
    m15_pdf_p = find_file(f"{prefix}_m15_pdf_{snap_tag}.csv")
    if not (ts_p and cb_p):
        return None

    ts = pd.read_csv(ts_p)
    cb = pd.read_csv(cb_p)
    cb_ex = cb[cb["exclude_kz0"] == 1].reset_index(drop=True)
    cb_in = cb[cb["exclude_kz0"] == 0].reset_index(drop=True)

    # Compute local shell-to-shell spectral slopes dlog(E_shell/dk)/dlog(k_mid)
    shell_slopes = []
    for i in range(1, len(cb_ex)):
        s0, s1 = cb_ex.iloc[i - 1], cb_ex.iloc[i]
        ep0 = s0["E_p_shell"] / (s0["k_hi"] - s0["k_lo"])
        ep1 = s1["E_p_shell"] / (s1["k_hi"] - s1["k_lo"])
        em0 = s0["E_m_shell"] / (s0["k_hi"] - s0["k_lo"])
        em1 = s1["E_m_shell"] / (s1["k_hi"] - s1["k_lo"])
        dk = math.log(s1["k_mid"] / s0["k_mid"])
        shell_slopes.append({
            "k_from": round(float(s0["k_mid"]), 2),
            "k_to": round(float(s1["k_mid"]), 2),
            "dlogEp_dlogk": round(math.log(ep1 / ep0) / dk, 3) if (ep0 > 0 and ep1 > 0) else None,
            "dlogEm_dlogk": round(math.log(em1 / em0) / dk, 3) if (em0 > 0 and em1 > 0) else None,
        })

    # Select genuine power-law inertial shells (exclude outer peak k<5 and deep dissipation k > 0.55*kmax)
    kmax_sp = None
    spec_fits = {}
    if sp_p:
        sp = pd.read_csv(sp_p)
        kmax_sp = int(sp["k_perp"].max())
        # Fit multiple clean inertial subranges
        for lbl, klo_f, khi_f in [
            ("k6_to_k22", 6, min(22, int(kmax_sp * 0.6))),
            ("k6_to_k36", 6, min(36, int(kmax_sp * 0.5))),
            ("k8_to_k40", 8, min(40, int(kmax_sp * 0.5))),
            ("k8_to_k21", 8, min(21, int(kmax_sp * 0.55))),
        ]:
            if khi_f > klo_f + 3:
                sub = sp[(sp["k_perp"] >= klo_f) & (sp["k_perp"] <= khi_f) & (sp["Ep"] > 0) & (sp["Em"] > 0)]
                if len(sub) >= 4:
                    spec_fits[lbl] = {
                        "k_range": [int(klo_f), int(khi_f)],
                        "alpha_Ep": round(float(np.polyfit(np.log(sub["k_perp"]), np.log(sub["Ep"]), 1)[0]), 3),
                        "alpha_Em": round(float(np.polyfit(np.log(sub["k_perp"]), np.log(sub["Em"]), 1)[0]), 3),
                    }

    # For hyper-p8 resolved runs, inertial shells are those with k_mid in [5.5, 0.5*kmax_sp]; else legacy rule
    if kmax_sp is not None and kmax_sp >= 60:
        inert = cb_ex[(cb_ex["k_mid"] >= 5.5) & (cb_ex["k_mid"] <= 0.52 * kmax_sp)].reset_index(drop=True)
    elif len(cb_ex) >= 6:
        inert = cb_ex[(cb_ex["k_mid"] >= 5.5) & (cb_ex["k_mid"] <= 20.0)].reset_index(drop=True)
    elif len(cb_ex) >= 4:
        inert = cb_ex.iloc[-2:].reset_index(drop=True)
    else:
        inert = cb_ex

    ks_dict = {}
    if pdf_p and len(inert) >= 2:
        df_pdf = pd.read_csv(pdf_p)
        k1, k2 = inert["k_mid"].iloc[0], inert["k_mid"].iloc[-1]
        for col in ["p_chi_m_al", "p_chi_m_bare", "p_chi_p_al", "p_chi_m_globB0", "p_chi_m_loc", "p_chi_p_loc"]:
            v = pdf_ks_distance(df_pdf, "k_mid", k1, k2, col, "log10_chi_center", excl=1)
            if v is not None:
                ks_dict[col] = round(v, 4)

    # Exact Mallet+15 two-point local-field-line summary
    m15_summary = None
    if m15_p:
        dm = pd.read_csv(m15_p)
        m15_summary = {}
        for excl_flag, tag_e in [(1, "excl2d"), (0, "incl2d")]:
            sub = dm[dm["exclude_kz0"] == excl_flag].sort_values("k_eff").reset_index(drop=True)
            # Inertial scale range: k_eff in [5.5, 0.38*kmax_sp] (or [5.5, 15] for N=128, [4, 8] for N=64)
            khi_m15 = (0.38 * kmax_sp) if (kmax_sp and kmax_sp >= 60) else (15.0 if (kmax_sp and kmax_sp >= 35) else 8.0)
            s_in = sub[(sub["k_eff"] >= 5.0) & (sub["k_eff"] <= khi_m15)].reset_index(drop=True)
            if len(s_in) < 2:
                s_in = sub.iloc[max(0, len(sub)//2 - 1):min(len(sub), len(sub)//2 + 2)].reset_index(drop=True)
            m15_ks_ep, m15_ks_max, m15_ks_max_pair, m15_ks_med = {}, {}, {}, {}
            core_ks_ep, core_ks_max, core_ks_max_pair, core_ks_med = {}, {}, {}, {}
            core_keff = None
            if m15_pdf_p and len(s_in) >= 2:
                dfmp = pd.read_csv(m15_pdf_p)
                lams = list(s_in["lambda"].values)
                keffs = list(s_in["k_eff"].values)
                cols = ["p_tauA_m", "p_taunl_m_al", "p_chi_m_al", "p_chi_m_bare",
                        "p_tauA_p", "p_taunl_p_al", "p_chi_p_al", "p_chi_p_bare"]
                for col in cols:
                    pw = pdf_pairwise_ks(dfmp, "lambda", lams, keffs, col, "log10_center", excl=excl_flag)
                    if pw is not None:
                        m15_ks_ep[col] = pw["endpoint"]
                        m15_ks_max[col] = pw["max_pair"]
                        m15_ks_max_pair[col] = pw["max_pair_scales"]
                        m15_ks_med[col] = pw["med_pair"]
                if len(s_in) >= 6:
                    c_lams = lams[1:-1]
                    c_keffs = keffs[1:-1]
                    core_keff = [round(float(x), 2) for x in c_keffs]
                    for col in cols:
                        pw = pdf_pairwise_ks(dfmp, "lambda", c_lams, c_keffs, col, "log10_center", excl=excl_flag)
                        if pw is not None:
                            core_ks_ep[col] = pw["endpoint"]
                            core_ks_max[col] = pw["max_pair"]
                            core_ks_max_pair[col] = pw["max_pair_scales"]
                            core_ks_med[col] = pw["med_pair"]
            m15_entry = {
                "inertial_k_eff": [round(float(x), 2) for x in s_in["k_eff"]],
                "inertial_lambda": [round(float(x), 4) for x in s_in["lambda"]],
                "chi_m_al_range": [round(float(s_in["med_chi_m_al"].min()), 4), round(float(s_in["med_chi_m_al"].max()), 4)],
                "chi_m_al_med": round(float(s_in["med_chi_m_al"].median()), 4),
                "chi_m_bare_med": round(float(s_in["med_chi_m_bare"].median()), 4),
                "chi_p_al_range": [round(float(s_in["med_chi_p_al"].min()), 4), round(float(s_in["med_chi_p_al"].max()), 4)],
                "chi_p_al_med": round(float(s_in["med_chi_p_al"].median()), 4),
                "asymmetry_ratio_m_over_p": round(float((s_in["med_chi_m_al"] / s_in["med_chi_p_al"]).median()), 2),
                "ks_endpoint_inertial_span": m15_ks_ep,
                "scales": sub.to_dict(orient="records"),
            }
            if m15_ks_max:
                m15_entry["ks_max_pairwise_inertial_span"] = m15_ks_max
                m15_entry["ks_max_pair_scales_inertial_span"] = m15_ks_max_pair
                m15_entry["ks_med_pairwise_inertial_span"] = m15_ks_med
            if core_keff is not None:
                m15_entry["core_k_eff"] = core_keff
                m15_entry["ks_endpoint_core_span"] = core_ks_ep
                m15_entry["ks_max_pairwise_core_span"] = core_ks_max
                m15_entry["ks_max_pair_scales_core_span"] = core_ks_max_pair
                m15_entry["ks_med_pairwise_core_span"] = core_ks_med
            m15_summary[tag_e] = m15_entry

    val_snap = float(snap_tag[1:])
    coord_col = "a" if snap_tag.startswith("a") else "t"
    i_sn = (ts[coord_col] - val_snap).abs().idxmin()
    row_sn = ts.loc[i_sn]
    row_0 = ts.iloc[0]

    sc_s = float(inert["sigma_c_shell"].median())
    r_amp_th = math.sqrt(max(1.0 - sc_s, 0.0) / max(1.0 + sc_s, 1e-12))
    kpar_rat = float((inert["kpar_loc_m"] / inert["kpar_loc_p"]).median())
    obs_chi_rat = float((inert["med_chi_p_al"] / inert["med_chi_m_al"]).median())

    inert_dict = {
        "n_shells": int(len(inert)),
        "k_mids": [round(float(x), 2) for x in inert["k_mid"]],
        "sigma_c_med": round(sc_s, 4),
        "sigma_r_med": round(float(inert["sigma_r_shell"].median()), 4),
        "sin_theta_med": round(float(inert["sin_theta_mean"].median()), 4),
        "med_chi_m_al": round(float(inert["med_chi_m_al"].median()), 4),
        "iqr_chi_m_al": [round(float(inert["iqr_lo_m_al"].median()), 4), round(float(inert["iqr_hi_m_al"].median()), 4)],
        "med_chi_m_bare": round(float(inert["med_chi_m_bare"].median()), 4),
        "med_chi_m_globB0": round(float(inert["med_chi_m_globB0"].median()), 4),
        "med_chi_p_al": round(float(inert["med_chi_p_al"].median()), 4),
        "iqr_chi_p_al": [round(float(inert["iqr_lo_p_al"].median()), 4), round(float(inert["iqr_hi_p_al"].median()), 4)],
        "med_chi_p_bare": round(float(inert["med_chi_p_bare"].median()), 4),
        "obs_chi_p_over_m": round(obs_chi_rat, 4),
        "thm2_pred_chi_p_over_m": round(r_amp_th * kpar_rat, 4),
        "kpar_m_over_p": round(kpar_rat, 4),
        "ks_shells": ks_dict,
    }
    if "med_chi_m_loc" in inert.columns:
        inert_dict["med_chi_m_loc_range"] = [round(float(inert["med_chi_m_loc"].min()), 4), round(float(inert["med_chi_m_loc"].max()), 4)]
        inert_dict["med_chi_m_loc_med"] = round(float(inert["med_chi_m_loc"].median()), 4)
        inert_dict["med_chi_p_loc_med"] = round(float(inert["med_chi_p_loc"].median()), 4)

    return {
        "prefix": prefix, "snap": snap_tag,
        "init_global": {
            "Ep": float(row_0["Ep"]), "Em": float(row_0["Em"]), "sigma_c": float(row_0["sigma_c"]),
            "chi_A_m": float(row_0["chi_A_m"]), "chi_A_p": float(row_0["chi_A_p"]), "chi_exp_m": float(row_0["chi_exp_m"]),
        },
        "snap_global": {
            "t": float(row_sn["t"]), "a": float(row_sn["a"]),
            "Ep": float(row_sn["Ep"]), "Em": float(row_sn["Em"]),
            "sigma_c": float(row_sn["sigma_c"]), "sigma_r": float(row_sn["sigma_r"]),
            "frac_2d_E": float(row_sn["frac_2d_E"]), "frac_2d_Eb": float(row_sn["frac_2d_Eb"]),
            "chi_A_m": float(row_sn["chi_A_m"]), "chi_A_p": float(row_sn["chi_A_p"]), "chi_exp_m": float(row_sn["chi_exp_m"]),
        },
        "inertial_cb_excl2d": inert_dict,
        "shell_local_slopes_excl2d": shell_slopes,
        "spec_powerlaw_fits": spec_fits,
        "mallet15": m15_summary,
        "shells_excl2d": cb_ex.to_dict(orient="records"),
    }


def summarize_cmhd_run(prefix, snap_tag, existing_snap=None, nmin=30):
    """Summarize 3D Compressible EBM-MHD structure functions with inversions bounded
    strictly by the populated parallel lags (n_par >= nmin and S2_par > 0) used in each fit."""
    sf_p = find_file(f"{prefix}_sf_{snap_tag}.csv")
    mod_p = find_file(f"{prefix}_modes_{snap_tag}.csv")
    if not sf_p:
        return existing_snap

    df = pd.read_csv(sf_p)
    if mod_p:
        modes = pd.read_csv(mod_p).iloc[0].to_dict()
        modes = {k: float(v) for k, v in modes.items()}
    elif existing_snap and "modes" in existing_snap:
        modes = existing_snap["modes"]
    else:
        modes = {}

    by_cut = {}
    for (cdeg, clean), g in df.groupby(["cut_deg", "clean_alf"]):
        ck = f"{'outer' if cdeg < 0 else 'cut'}{int(abs(cdeg))}_clean{int(clean)}"
        g = g.sort_values("ell_mid").reset_index(drop=True)
        vA = float(g["vA_mean"].iloc[0])

        def fit_alpha(col, cnt_col):
            ok = (g[cnt_col] >= nmin) & (g[col] > 0)
            if ok.sum() < 3:
                return None
            sl = float(np.polyfit(np.log(g.loc[ok, "ell_mid"]), np.log(g.loc[ok, col]), 1)[0])
            return round(-(1.0 + sl), 3)

        def eval_inv(sp, spe, adv):
            ok = (g["n_par"] >= nmin) & (g[sp] > 0)
            if ok.sum() < 3:
                return None
            ells_pop = g.loc[ok, "ell_mid"].values.astype(float)
            lmin, lmax = float(ells_pop.min()), float(ells_pop.max())
            sl, ic = np.polyfit(np.log(ells_pop), np.log(g.loc[ok, sp].values.astype(float)), 1)
            if sl <= 0.1:
                return None
            all_al, all_ba, all_rat = [], [], []
            in_al, in_ba, in_rat = [], [], []
            out_lags = []
            max_ext, min_rat = 0.0, 1e9
            for _, r in g.iterrows():
                if r["n_perp"] >= nmin and r[spe] > 0 and r[adv] > 0:
                    ep = math.exp((math.log(float(r[spe])) - ic) / sl)
                    st = float(r["sin_th_perp"]) if r["sin_th_perp"] > 0 else 1.0
                    el = float(r["ell_mid"])
                    chi_ba = (ep / vA) / (el / math.sqrt(float(r[adv])))
                    chi_al = chi_ba * st
                    rat = ep / el
                    in_r = (lmin <= ep <= lmax)
                    max_ext = max(max_ext, ep / lmax)
                    min_rat = min(min_rat, ep / lmin)
                    all_al.append(chi_al); all_ba.append(chi_ba); all_rat.append(rat)
                    if in_r:
                        in_al.append(chi_al); in_ba.append(chi_ba); in_rat.append(rat)
                    else:
                        out_lags.append({
                            "ell_perp": round(el, 6),
                            "ell_par": round(ep, 6),
                            "ratio_to_lmin": round(ep / lmin, 3),
                            "ratio_to_lmax": round(ep / lmax, 3),
                            "chi_al": round(chi_al, 4),
                        })
            if not all_al:
                return None
            return {
                "fit_par_ell_range": [round(lmin, 6), round(lmax, 6)],
                "n_par_fit_lags": int(ok.sum()),
                "n_total": len(all_al),
                "n_inrange": len(in_al),
                "med_chi_al_all": round(float(np.median(all_al)), 3),
                "med_chi_bare_all": round(float(np.median(all_ba)), 3),
                "med_chi_al_inrange": round(float(np.median(in_al)), 3) if in_al else None,
                "med_chi_bare_inrange": round(float(np.median(in_ba)), 3) if in_ba else None,
                "ell_par_over_perp_all": round(float(np.median(all_rat)), 3),
                "ell_par_over_perp_inrange": round(float(np.median(in_rat)), 3) if in_rat else None,
                "min_ratio_to_lmin": round(min_rat, 3),
                "max_extrap_ratio": round(max_ext, 3),
                "out_of_range_lags": out_lags,
            }

        im = eval_inv("S2m_par", "S2m_perp", "S2p_perp")
        ip = eval_inv("S2p_par", "S2p_perp", "S2m_perp")
        by_cut[ck] = {
            "cut_deg": float(cdeg),
            "clean_alf": int(clean),
            "n_par_tot": int(g["n_par"].sum()),
            "n_perp_tot": int(g["n_perp"].sum()),
            "alpha_B_par": fit_alpha("S2b_par", "n_par"),
            "alpha_B_perp": fit_alpha("S2b_perp", "n_perp"),
            "alpha_zp_par": fit_alpha("S2p_par", "n_par"),
            "alpha_zp_perp": fit_alpha("S2p_perp", "n_perp"),
            "alpha_zm_par": fit_alpha("S2m_par", "n_par"),
            "alpha_zm_perp": fit_alpha("S2m_perp", "n_perp"),
            "med_chi_m_al": im["med_chi_al_inrange"] if im else None,
            "med_chi_m_al_inrange": im["med_chi_al_inrange"] if im else None,
            "med_chi_m_al_all": im["med_chi_al_all"] if im else None,
            "med_chi_m_bare": im["med_chi_bare_inrange"] if im else None,
            "med_chi_m_bare_all": im["med_chi_bare_all"] if im else None,
            "ell_par_over_perp_m": im["ell_par_over_perp_inrange"] if im else None,
            "n_inrange_m": im["n_inrange"] if im else 0,
            "n_total_m": im["n_total"] if im else 0,
            "fit_par_ell_range_m": im["fit_par_ell_range"] if im else None,
            "min_ratio_to_lmin_m": im["min_ratio_to_lmin"] if im else None,
            "max_extrap_m": im["max_extrap_ratio"] if im else None,
            "out_of_range_m": im["out_of_range_lags"] if im else [],
            "med_chi_p_al": ip["med_chi_al_inrange"] if ip else None,
            "med_chi_p_al_inrange": ip["med_chi_al_inrange"] if ip else None,
            "med_chi_p_al_all": ip["med_chi_al_all"] if ip else None,
            "med_chi_p_bare": ip["med_chi_bare_inrange"] if ip else None,
            "med_chi_p_bare_all": ip["med_chi_bare_all"] if ip else None,
            "ell_par_over_perp_p": ip["ell_par_over_perp_inrange"] if ip else None,
            "n_inrange_p": ip["n_inrange"] if ip else 0,
            "n_total_p": ip["n_total"] if ip else 0,
            "fit_par_ell_range_p": ip["fit_par_ell_range"] if ip else None,
            "min_ratio_to_lmin_p": ip["min_ratio_to_lmin"] if ip else None,
            "max_extrap_p": ip["max_extrap_ratio"] if ip else None,
            "out_of_range_p": ip["out_of_range_lags"] if ip else [],
        }

    return {"prefix": prefix, "snap": snap_tag, "modes": modes, "by_cut": by_cut}


def main():
    out_json = os.path.join(SUB_DIR, "dns_cb_summary.json")
    if os.path.exists(out_json):
        out = json.load(open(out_json))
    else:
        out = {"suite_a_rmhd": {}, "suite_b_cmhd": {}}

    # Relabel any legacy endpoint-only KS dicts in suite_a_rmhd so every KS is labeled unambiguously
    for pref, snaps in out.get("suite_a_rmhd", {}).items():
        for tg, rec in snaps.items():
            m15 = rec.get("mallet15")
            if isinstance(m15, dict):
                for tag_e in ("excl2d", "incl2d"):
                    if tag_e in m15 and "ks_across_inertial_span" in m15[tag_e]:
                        m15[tag_e]["ks_endpoint_inertial_span"] = m15[tag_e].pop("ks_across_inertial_span")
            icb = rec.get("inertial_cb_excl2d")
            if isinstance(icb, dict) and "ks_shells" in icb:
                icb["ks_shells_endpoint"] = icb.pop("ks_shells")

    new_rmhd_specs = [
        ("rmhd_imb_128x64_p8", ["a1.80", "a3.00", "a4.00"]),
        ("rmhd_imb_128x128_p8", ["a4.00"]),
        ("rmhd_imb_256x64_p8", ["a2.50", "a3.20", "a4.00"]),
        ("rmhd_hom_bal_128x64_p8", ["t2.50", "t3.50"]),
        ("rmhd_supercrit_64_p8", ["a1.20", "a2.00", "a4.00"]),
    ]
    for pref, tags in new_rmhd_specs:
        d = out.get("suite_a_rmhd", {}).get(pref, {})
        for tg in tags:
            r = summarize_rmhd_run(pref, tg)
            if r is not None:
                # Preserve archived endpoint KS if raw pdf CSV is not present locally
                if tg in d:
                    if d[tg].get("mallet15") and r.get("mallet15"):
                        for tag_e in ("excl2d", "incl2d"):
                            if not r["mallet15"][tag_e]["ks_endpoint_inertial_span"]:
                                old_ep = d[tg]["mallet15"].get(tag_e, {}).get("ks_endpoint_inertial_span")
                                if old_ep:
                                    r["mallet15"][tag_e]["ks_endpoint_inertial_span"] = old_ep
                    old_sh = d[tg].get("inertial_cb_excl2d", {}).get("ks_shells_endpoint")
                    if "ks_shells" in r.get("inertial_cb_excl2d", {}):
                        sh_new = r["inertial_cb_excl2d"].pop("ks_shells")
                        r["inertial_cb_excl2d"]["ks_shells_endpoint"] = sh_new if sh_new else (old_sh or {})
                    if not r.get("spec_powerlaw_fits") and d[tg].get("spec_powerlaw_fits"):
                        r["spec_powerlaw_fits"] = d[tg]["spec_powerlaw_fits"]
                d[tg] = r
        if d:
            out["suite_a_rmhd"][pref] = d

    # Update Suite B compressible EBM-MHD with populated-parallel-lag inversion bounds
    cmhd_specs = [
        ("cmhd_imb_64", ["a1.50", "a2.00", "a2.50", "a4.00"]),
        ("cmhd_imb_64_dt2", ["a1.50", "a2.00", "a2.50", "a4.00"]),
        ("cmhd_imb_96", ["a1.50", "a2.00", "a2.50", "a3.00"]),
        ("cmhd_imb_128", ["a1.50"]),
        ("cmhd_bal_64", ["a1.50", "a2.00", "a2.50", "a4.00"]),
        ("cmhd_mix_96", ["a1.50", "a2.00", "a2.50"]),
    ]
    for pref, tags in cmhd_specs:
        d = out.get("suite_b_cmhd", {}).get(pref, {})
        for tg in tags:
            r = summarize_cmhd_run(pref, tg, existing_snap=d.get(tg))
            if r is not None:
                d[tg] = r
        if d:
            out["suite_b_cmhd"][pref] = d

    with open(out_json, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Updated {out_json}")

    # Copy key compact CSVs for new runs into submission/
    for fn in [
        "rmhd_imb_128x64_p8_ts.csv", "rmhd_imb_128x64_p8_spec_a4.00.csv",
        "rmhd_imb_128x64_p8_cb_a4.00.csv", "rmhd_imb_128x64_p8_m15_a4.00.csv",
        "rmhd_imb_128x64_p8_m15_pdf_a4.00.csv",
        "rmhd_imb_128x128_p8_ts.csv", "rmhd_imb_128x128_p8_spec_a4.00.csv",
        "rmhd_imb_128x128_p8_cb_a4.00.csv", "rmhd_imb_128x128_p8_m15_a4.00.csv",
        "rmhd_imb_128x128_p8_m15_pdf_a4.00.csv",
        "rmhd_imb_256x64_p8_ts.csv", "rmhd_imb_256x64_p8_spec_a4.00.csv",
        "rmhd_imb_256x64_p8_cb_a4.00.csv", "rmhd_imb_256x64_p8_m15_a4.00.csv",
        "rmhd_imb_256x64_p8_m15_pdf_a4.00.csv", "rmhd_imb_256x64_p8_tau_pdf_a4.00.csv",
        "rmhd_hom_bal_128x64_p8_ts.csv", "rmhd_hom_bal_128x64_p8_spec_t3.50.csv",
        "rmhd_hom_bal_128x64_p8_cb_t3.50.csv", "rmhd_hom_bal_128x64_p8_m15_t3.50.csv",
        "rmhd_hom_bal_128x64_p8_m15_pdf_t3.50.csv",
        "rmhd_supercrit_64_p8_ts.csv", "rmhd_supercrit_64_p8_cb_a4.00.csv", "rmhd_supercrit_64_p8_m15_a4.00.csv",
        "cmhd_imb_64_sf_a1.50.csv", "cmhd_imb_64_sf_a4.00.csv", "cmhd_imb_64_dt2_sf_a1.50.csv",
        "cmhd_bal_64_sf_a2.00.csv", "cmhd_imb_96_sf_a1.50.csv", "cmhd_imb_96_sf_a3.00.csv",
        "cmhd_imb_128_sf_a1.50.csv", "cmhd_imb_128_modes_a1.50.csv",
        "cmhd_mix_96_sf_a1.50.csv", "cmhd_mix_96_sf_a2.00.csv", "cmhd_mix_96_sf_a2.50.csv",
    ]:
        src = find_file(fn)
        if src and os.path.abspath(src) != os.path.abspath(os.path.join(SUB_DIR, fn)):
            shutil.copy2(src, os.path.join(SUB_DIR, fn))

    print("\n=== NEW HYPER-k^8 SUITE A DIGEST ===")
    for pref, _ in new_rmhd_specs:
        if pref not in out["suite_a_rmhd"]:
            continue
        for tg, r in out["suite_a_rmhd"][pref].items():
            g = r["snap_global"]
            m15 = (r.get("mallet15") or {}).get("excl2d")
            fits = r.get("spec_powerlaw_fits", {})
            print(f"  {pref:24s} ({tg}): sc={g['sigma_c']:+.3f} sr={g['sigma_r']:+.3f} 2D={g['frac_2d_E']:.3f} | fits={fits}")
            if m15:
                print(f"     M15 excl2d k_eff={m15['inertial_k_eff']}: chi-_al={m15['chi_m_al_range']} (med={m15['chi_m_al_med']}) | "
                      f"chi+_al={m15['chi_p_al_range']} (med={m15['chi_p_al_med']}, asym={m15['asymmetry_ratio_m_over_p']}x) | "
                      f"KS_ep={m15.get('ks_endpoint_inertial_span')} | KS_max={m15.get('ks_max_pairwise_inertial_span')}")


if __name__ == "__main__":
    main()
