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
    os.path.join(REPO_ROOT, ".tmp", "runs"),
    os.path.join(REPO_ROOT, ".tmp", "PC-003160"),
    SUB_DIR,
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
            m15_ks = {}
            if m15_pdf_p and len(s_in) >= 2:
                dfmp = pd.read_csv(m15_pdf_p)
                l1, l2 = s_in["lambda"].iloc[0], s_in["lambda"].iloc[-1]
                for col in ["p_tauA_m", "p_taunl_m_al", "p_chi_m_al", "p_chi_m_bare",
                            "p_tauA_p", "p_taunl_p_al", "p_chi_p_al", "p_chi_p_bare"]:
                    v = pdf_ks_distance(dfmp, "lambda", l1, l2, col, "log10_center", excl=excl_flag)
                    if v is not None:
                        m15_ks[col] = round(v, 4)
            m15_summary[tag_e] = {
                "inertial_k_eff": [round(float(x), 2) for x in s_in["k_eff"]],
                "inertial_lambda": [round(float(x), 4) for x in s_in["lambda"]],
                "chi_m_al_range": [round(float(s_in["med_chi_m_al"].min()), 4), round(float(s_in["med_chi_m_al"].max()), 4)],
                "chi_m_al_med": round(float(s_in["med_chi_m_al"].median()), 4),
                "chi_m_bare_med": round(float(s_in["med_chi_m_bare"].median()), 4),
                "chi_p_al_range": [round(float(s_in["med_chi_p_al"].min()), 4), round(float(s_in["med_chi_p_al"].max()), 4)],
                "chi_p_al_med": round(float(s_in["med_chi_p_al"].median()), 4),
                "asymmetry_ratio_m_over_p": round(float((s_in["med_chi_m_al"] / s_in["med_chi_p_al"]).median()), 2),
                "ks_across_inertial_span": m15_ks,
                "scales": sub.to_dict(orient="records"),
            }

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


def main():
    out_json = os.path.join(SUB_DIR, "dns_cb_summary.json")
    if os.path.exists(out_json):
        out = json.load(open(out_json))
    else:
        out = {"suite_a_rmhd": {}, "suite_b_cmhd": {}}

    new_rmhd_specs = [
        ("rmhd_imb_128x64_p8", ["a1.80", "a3.00", "a4.00"]),
        ("rmhd_imb_128x128_p8", ["a4.00"]),
        ("rmhd_imb_256x64_p8", ["a2.50", "a3.20", "a4.00"]),
        ("rmhd_hom_bal_128x64_p8", ["t2.50", "t3.50"]),
        ("rmhd_supercrit_64_p8", ["a1.20", "a2.00", "a4.00"]),
    ]
    for pref, tags in new_rmhd_specs:
        d = {}
        for tg in tags:
            r = summarize_rmhd_run(pref, tg)
            if r is not None:
                d[tg] = r
        if d:
            out["suite_a_rmhd"][pref] = d

    with open(out_json, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Updated {out_json}")

    # Copy key compact CSVs for new runs into submission/
    for fn in [
        "rmhd_imb_128x64_p8_ts.csv", "rmhd_imb_128x64_p8_spec_a4.00.csv",
        "rmhd_imb_128x64_p8_cb_a4.00.csv", "rmhd_imb_128x64_p8_m15_a4.00.csv",
        "rmhd_imb_128x128_p8_m15_a4.00.csv",
        "rmhd_imb_256x64_p8_ts.csv", "rmhd_imb_256x64_p8_spec_a4.00.csv",
        "rmhd_imb_256x64_p8_cb_a4.00.csv", "rmhd_imb_256x64_p8_m15_a4.00.csv",
        "rmhd_imb_256x64_p8_m15_pdf_a4.00.csv", "rmhd_imb_256x64_p8_tau_pdf_a4.00.csv",
        "rmhd_hom_bal_128x64_p8_spec_t3.50.csv", "rmhd_hom_bal_128x64_p8_m15_t3.50.csv",
        "rmhd_supercrit_64_p8_ts.csv", "rmhd_supercrit_64_p8_cb_a4.00.csv", "rmhd_supercrit_64_p8_m15_a4.00.csv",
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
                      f"chi+_al={m15['chi_p_al_range']} (med={m15['chi_p_al_med']}, asym={m15['asymmetry_ratio_m_over_p']}x) | KS={m15['ks_across_inertial_span']}")


if __name__ == "__main__":
    main()
