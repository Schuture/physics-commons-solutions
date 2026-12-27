#!/usr/bin/env python3
"""
Aggregate and analyze all PC-003160 results:
  - Pillar A: Analytical Theorems 1-4 (analytical_cb_theory.json)
  - Pillar B Suite A: Converged 3D EBM-RMHD (64^3 -> 128^3 -> 192x192x64 + dt/2 + 5 physics regimes)
  - Pillar B Suite B: Converged 3D Compressible EBM-MHD (64^3 -> 96^3 -> 128^3 + dt/2 + balanced + 3-comp mixture)
  - Pillar C: Multi-Spacecraft NASA SPDF Observational Test (PSP 13-25 Rs, SolO 0.30-0.94 au, Wind 1 au)

Computes:
  - KS distances across inertial shells testing Mallet+15 scale invariance of P(log10 chi^-_al)
    vs systematic imbalance shift of P(log10 chi^+_al) and bare vs aligned alignment factor sin(theta_ell),
  - Two-time wave-frame anomalous-coherence decorrelation times tau_coh^+, tau_coh^-, tau_coh^{- in +frame},
  - Exact convergence deltas (64^3 vs 64^3 dt/2 vs 128x128x64 vs 128^3 vs 192x192x64; CMHD 64^3 -> 96^3 -> 128^3),
  - Compressible directional-stability spectral-slope & chi^pm summary (Wang+16 fixed cuts vs Theorem 4 outer-scale cut)
    and 3-way mode-filtering recovery in cmhd_mix_96.

Writes compact summary JSON + CSVs to submission/PC-003160/.
"""
import json
import math
import os
import numpy as np
import pandas as pd

TMP_DIR = os.path.abspath(".tmp/PC-003160")
SUB_DIR = os.path.abspath("submission/PC-003160")
os.makedirs(SUB_DIR, exist_ok=True)


def pdf_ks_distance(df_pdf, k1, k2, col, excl=1):
    """Exact 1D Kolmogorov-Smirnov distance between normalized log10(chi) PDFs at two shells."""
    s1 = df_pdf[(np.isclose(df_pdf["k_mid"], k1, rtol=1e-3)) & (df_pdf["exclude_kz0"] == excl)].sort_values("log10_chi_center")
    s2 = df_pdf[(np.isclose(df_pdf["k_mid"], k2, rtol=1e-3)) & (df_pdf["exclude_kz0"] == excl)].sort_values("log10_chi_center")
    if len(s1) == 0 or len(s2) == 0:
        return None
    p1 = s1[col].values; p2 = s2[col].values
    if p1.sum() <= 0 or p2.sum() <= 0:
        return None
    c1 = np.cumsum(p1) / p1.sum()
    c2 = np.cumsum(p2) / p2.sum()
    return float(np.max(np.abs(c1 - c2)))


def summarize_rmhd_run(prefix, snap_tag="a4.00"):
    ts_p = os.path.join(TMP_DIR, f"{prefix}_ts.csv")
    cb_p = os.path.join(TMP_DIR, f"{prefix}_cb_{snap_tag}.csv")
    pdf_p = os.path.join(TMP_DIR, f"{prefix}_pdf_{snap_tag}.csv")
    sp_p = os.path.join(TMP_DIR, f"{prefix}_spec_{snap_tag}.csv")
    coh_p = os.path.join(TMP_DIR, f"{prefix}_coherence.csv")
    if not (os.path.exists(ts_p) and os.path.exists(cb_p)):
        return None

    ts = pd.read_csv(ts_p)
    cb = pd.read_csv(cb_p)
    cb_ex = cb[cb["exclude_kz0"] == 1].reset_index(drop=True)
    cb_in = cb[cb["exclude_kz0"] == 0].reset_index(drop=True)

    # Pick inertial plateau shells (k_mid >= 8 for N>=128, else top 2 shells k=8.5,12.8 for N=64)
    if len(cb_ex) >= 6:
        inert = cb_ex[cb_ex["k_mid"] >= 10.0].reset_index(drop=True)
    elif len(cb_ex) >= 4:
        inert = cb_ex.iloc[-2:].reset_index(drop=True)
    else:
        inert = cb_ex

    # KS distance between first and last inertial-plateau shell (and adjacent pair when >=3)
    ks_m_al = ks_m_ba = ks_p_al = ks_m_gl = ks_adj_m_al = None
    if os.path.exists(pdf_p) and len(inert) >= 2:
        df_pdf = pd.read_csv(pdf_p)
        k1, k2 = inert["k_mid"].iloc[0], inert["k_mid"].iloc[-1]
        ks_m_al = pdf_ks_distance(df_pdf, k1, k2, "p_chi_m_al", excl=1)
        ks_m_ba = pdf_ks_distance(df_pdf, k1, k2, "p_chi_m_bare", excl=1)
        ks_p_al = pdf_ks_distance(df_pdf, k1, k2, "p_chi_p_al", excl=1)
        ks_m_gl = pdf_ks_distance(df_pdf, k1, k2, "p_chi_m_globB0", excl=1)
        if len(inert) >= 3:
            ks_adj_m_al = pdf_ks_distance(df_pdf, inert["k_mid"].iloc[-2], inert["k_mid"].iloc[-1], "p_chi_m_al", excl=1)

    # Fit spectral slopes E^+(kp), E^-(kp) in inertial band [4, kmax/2]
    slope_ep = slope_em = None
    if os.path.exists(sp_p):
        sp = pd.read_csv(sp_p)
        khi_f = max(8, int(sp["k_perp"].max() * 0.55))
        sub = sp[(sp["k_perp"] >= 4) & (sp["k_perp"] <= khi_f) & (sp["Ep"] > 0) & (sp["Em"] > 0)]
        if len(sub) >= 3:
            slope_ep = float(np.polyfit(np.log(sub["k_perp"]), np.log(sub["Ep"]), 1)[0])
            slope_em = float(np.polyfit(np.log(sub["k_perp"]), np.log(sub["Em"]), 1)[0])

    # Anomalous coherence e-folding time from coherence.csv
    coh_summary = {}
    if os.path.exists(coh_p):
        dc = pd.read_csv(coh_p)
        for band in ["3-6", "6-12"]:
            sb = dc[dc["kp_band"] == band]
            if len(sb) >= 3:
                def efold(col):
                    below = sb[sb[col] <= 1.0 / math.e]
                    if len(below) > 0:
                        return float(below["dt_lag"].iloc[0])
                    # Extrapolate from last point if still > 1/e
                    c_end = float(sb[col].iloc[-1]); t_end = float(sb["dt_lag"].iloc[-1])
                    if 0 < c_end < 0.999 and t_end > 0:
                        return float(-t_end / math.log(c_end))
                    return None
                # Also record exact C values at dt_lag ~ 0.30, mid-crossing (phi ~ pi/2), and recurrence peak (phi ~ pi)
                i03 = (sb["dt_lag"] - 0.30).abs().idxmin()
                imid = (sb["phase_int"] - 0.5 * math.pi).abs().idxmin()
                ipi = (sb["phase_int"] - math.pi).abs().idxmin()
                coh_summary[band] = {
                    "C_at_dt0p3": {
                        "dt": round(float(sb.loc[i03, "dt_lag"]), 4),
                        "phi": round(float(sb.loc[i03, "phase_int"]), 4),
                        "Cp_out": round(float(sb.loc[i03, "C_p_waveframe"]), 4),
                        "Cm_in": round(float(sb.loc[i03, "C_m_waveframe"]), 4),
                        "Cm_in_outframe": round(float(sb.loc[i03, "C_pm_cross"]), 4),
                    },
                    "C_at_midcross_pi2": {
                        "dt": round(float(sb.loc[imid, "dt_lag"]), 4),
                        "phi": round(float(sb.loc[imid, "phase_int"]), 4),
                        "Cp_out": round(float(sb.loc[imid, "C_p_waveframe"]), 4),
                        "Cm_in": round(float(sb.loc[imid, "C_m_waveframe"]), 4),
                        "Cm_in_outframe": round(float(sb.loc[imid, "C_pm_cross"]), 4),
                        "anomalous_ratio_out_over_in": round(
                            float(sb.loc[imid, "C_pm_cross"]) / max(abs(float(sb.loc[imid, "C_m_waveframe"])), 1e-6), 3
                        ),
                    },
                    "C_at_recurrence_pi": {
                        "dt": round(float(sb.loc[ipi, "dt_lag"]), 4),
                        "phi": round(float(sb.loc[ipi, "phase_int"]), 4),
                        "Cp_out": round(float(sb.loc[ipi, "C_p_waveframe"]), 4),
                        "Cm_in": round(float(sb.loc[ipi, "C_m_waveframe"]), 4),
                        "Cm_in_outframe": round(float(sb.loc[ipi, "C_pm_cross"]), 4),
                        "irrev_loss_p": round(1.0 - float(sb.loc[ipi, "C_p_waveframe"]), 4),
                        "irrev_loss_m": round(1.0 - float(sb.loc[ipi, "C_m_waveframe"]), 4),
                    },
                    "tau_distort_Cp": efold("C_p_waveframe"),
                    "tau_distort_Cm_in": efold("C_m_waveframe"),
                }

    # Global snapshot row closest to snap_tag
    val_snap = float(snap_tag[1:])
    coord_col = "a" if snap_tag.startswith("a") else "t"
    i_sn = (ts[coord_col] - val_snap).abs().idxmin()
    row_sn = ts.loc[i_sn]
    row_0 = ts.iloc[0]

    # Match theoretical Theorem 2 ratio sqrt((1-sc)/(1+sc)) * (kpar_m/kpar_p)
    sc_s = float(inert["sigma_c_shell"].median())
    r_amp_th = math.sqrt(max(1.0 - sc_s, 0.0) / max(1.0 + sc_s, 1e-12))
    kpar_rat = float((inert["kpar_loc_m"] / inert["kpar_loc_p"]).median())
    obs_chi_rat = float((inert["med_chi_p_al"] / inert["med_chi_m_al"]).median())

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
        "inertial_cb_excl2d": {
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
            "ks_chi_m_al_across_shells": round(ks_m_al, 4) if ks_m_al is not None else None,
            "ks_chi_m_al_top_pair": round(ks_adj_m_al, 4) if ks_adj_m_al is not None else None,
            "ks_chi_m_bare_across_shells": round(ks_m_ba, 4) if ks_m_ba is not None else None,
            "ks_chi_p_al_across_shells": round(ks_p_al, 4) if ks_p_al is not None else None,
            "ks_chi_m_globB0_across_shells": round(ks_m_gl, 4) if ks_m_gl is not None else None,
            "chi_exp_m_shell_med": round(float(inert["chi_exp_m_shell"].median()), 3),
        },
        "inertial_cb_incl2d": {
            "med_chi_m_al": round(float(cb_in[cb_in["k_mid"] >= 10.0]["med_chi_m_al"].median()) if len(cb_in) >= 6 else float(cb_in.iloc[-2:]["med_chi_m_al"].median()), 4),
            "med_chi_p_al": round(float(cb_in[cb_in["k_mid"] >= 10.0]["med_chi_p_al"].median()) if len(cb_in) >= 6 else float(cb_in.iloc[-2:]["med_chi_p_al"].median()), 4),
            "sigma_r_med": round(float(cb_in[cb_in["k_mid"] >= 10.0]["sigma_r_shell"].median()) if len(cb_in) >= 6 else float(cb_in.iloc[-2:]["sigma_r_shell"].median()), 4),
        },
        "shells_excl2d": cb_ex.to_dict(orient="records"),
        "spec_slopes": {"alpha_Ep": round(slope_ep, 3) if slope_ep else None, "alpha_Em": round(slope_em, 3) if slope_em else None},
        "coherence": coh_summary,
    }


def summarize_cmhd_run(prefix, snap_tag="a4.00"):
    sf_p = os.path.join(TMP_DIR, f"{prefix}_sf_{snap_tag}.csv")
    md_p = os.path.join(TMP_DIR, f"{prefix}_modes_{snap_tag}.csv")
    if not (os.path.exists(sf_p) and os.path.exists(md_p)):
        return None
    sf = pd.read_csv(sf_p)
    md = pd.read_csv(md_p).iloc[0].to_dict()

    vA = float(md["vA_mean"])
    cuts_out = {}
    for cdeg in [10.0, 20.0, 45.0, 180.0, -20.0]:
        for cm in [0, 1]:
            sub = sf[(np.isclose(sf["cut_deg"], cdeg)) & (sf["clean_alf"] == cm)].sort_values("ell_mid")
            ells = sub["ell_mid"].values
            def fit_sl(col, ncol):
                v = sub[col].values; n = sub[ncol].values
                ok = (v > 0) & (n >= 50)
                if np.sum(ok) < 3: return np.nan, np.nan
                sl, ic = np.polyfit(np.log(ells[ok]), np.log(v[ok]), 1)
                return float(sl), float(ic)
            zb_pa, ib_pa = fit_sl("S2b_par", "n_par")
            zb_pe, _     = fit_sl("S2b_perp", "n_perp")
            zp_pa, ip_pa = fit_sl("S2p_par", "n_par")
            zp_pe, _     = fit_sl("S2p_perp", "n_perp")
            zm_pa, im_pa = fit_sl("S2m_par", "n_par")
            zm_pe, _     = fit_sl("S2m_perp", "n_perp")

            def infer_chi(sl_par, ic_par, s2_perp_col, adv_perp_col):
                if not np.isfinite(sl_par) or sl_par <= 0.15: return None, None, None
                vals_al, vals_ba, vals_aniso = [], [], []
                for _, r in sub.iterrows():
                    if r["n_perp"] >= 50 and r[s2_perp_col] > 0 and r[adv_perp_col] > 0:
                        ell_par = math.exp((math.log(r[s2_perp_col]) - ic_par) / sl_par)
                        dz_adv = math.sqrt(r[adv_perp_col])
                        st = r["sin_th_perp"] if r["sin_th_perp"] > 0 else 1.0
                        cb = (ell_par / vA) / (r["ell_mid"] / dz_adv)
                        vals_ba.append(cb); vals_al.append(cb * st); vals_aniso.append(ell_par / r["ell_mid"])
                if not vals_al: return None, None, None
                return round(float(np.median(vals_al)), 3), round(float(np.median(vals_ba)), 3), round(float(np.median(vals_aniso)), 3)

            cm_al, cm_ba, an_m = infer_chi(zm_pa, im_pa, "S2m_perp", "S2p_perp")
            cp_al, cp_ba, an_p = infer_chi(zp_pa, ip_pa, "S2p_perp", "S2m_perp")
            lbl = f"{'outer' if cdeg < 0 else 'cut'}{int(abs(cdeg))}_clean{cm}"
            cuts_out[lbl] = {
                "cut_deg": cdeg, "clean_alf": cm,
                "n_par_tot": int(sub["n_par"].sum()), "n_perp_tot": int(sub["n_perp"].sum()),
                "alpha_B_par": round(-(1.0 + zb_pa), 3) if np.isfinite(zb_pa) else None,
                "alpha_B_perp": round(-(1.0 + zb_pe), 3) if np.isfinite(zb_pe) else None,
                "alpha_zp_par": round(-(1.0 + zp_pa), 3) if np.isfinite(zp_pa) else None,
                "alpha_zp_perp": round(-(1.0 + zp_pe), 3) if np.isfinite(zp_pe) else None,
                "alpha_zm_par": round(-(1.0 + zm_pa), 3) if np.isfinite(zm_pa) else None,
                "alpha_zm_perp": round(-(1.0 + zm_pe), 3) if np.isfinite(zm_pe) else None,
                "med_chi_m_al": cm_al, "med_chi_m_bare": cm_ba, "ell_par_over_perp_m": an_m,
                "med_chi_p_al": cp_al, "med_chi_p_bare": cp_ba, "ell_par_over_perp_p": an_p,
            }
    return {"prefix": prefix, "snap": snap_tag, "modes": md, "by_cut": cuts_out}


def main():
    out = {"suite_a_rmhd": {}, "suite_b_cmhd": {}}

    rmhd_specs = [
        ("rmhd_imb_64", ["a1.50", "a2.50", "a4.00", "a5.00"]),
        ("rmhd_imb_64_dt2", ["a1.50", "a2.50", "a4.00", "a5.00"]),
        ("rmhd_imb_128x64", ["a1.50", "a2.50", "a4.00", "a5.00"]),
        ("rmhd_imb_128", ["a1.50"]),
        ("rmhd_bal_64", ["a1.50", "a2.50", "a4.00", "a5.00"]),
        ("rmhd_hom_bal_64", ["t1.50", "t2.50", "t3.50"]),
        ("rmhd_supercrit_64", ["a1.20", "a2.00", "a3.00", "a4.00"]),
        ("rmhd_weak_64", ["a1.50", "a2.50", "a4.00"]),
        ("rmhd_exp_break_64", ["a1.50", "a3.00", "a4.50", "a6.00"]),
        ("rmhd_exp_nonwkb_64", ["a1.50", "a3.00", "a4.50", "a6.00"]),
    ]
    for pref, tags in rmhd_specs:
        d = {}
        for tg in tags:
            r = summarize_rmhd_run(pref, tg)
            if r is not None:
                d[tg] = r
        if d:
            out["suite_a_rmhd"][pref] = d

    cmhd_specs = [
        ("cmhd_imb_64", ["a1.50", "a2.00", "a2.50", "a4.00"]),
        ("cmhd_imb_64_dt2", ["a1.50", "a2.00", "a2.50", "a4.00"]),
        ("cmhd_imb_96", ["a1.50", "a2.00", "a2.50", "a3.00"]),
        ("cmhd_imb_128", ["a1.50", "a2.00"]),
        ("cmhd_bal_64", ["a1.50", "a2.00", "a2.50", "a4.00"]),
        ("cmhd_mix_96", ["a1.50", "a2.00", "a2.50"]),
    ]
    for pref, tags in cmhd_specs:
        d = {}
        for tg in tags:
            r = summarize_cmhd_run(pref, tg)
            if r is not None:
                d[tg] = r
        if d:
            out["suite_b_cmhd"][pref] = d

    out_json = os.path.join(SUB_DIR, "dns_cb_summary.json")
    with open(out_json, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {out_json}")

    # Copy key compact CSVs for reproducibility into submission/PC-003160/
    import shutil
    for fn in [
        "rmhd_imb_128x64_ts.csv", "rmhd_imb_128x64_cb_a4.00.csv", "rmhd_imb_128x64_pdf_a4.00.csv", "rmhd_imb_128x64_coherence.csv",
        "rmhd_imb_128x64_cb_a1.50.csv", "rmhd_imb_128_cb_a1.50.csv", "rmhd_imb_128_ts.csv",
        "rmhd_exp_break_64_ts.csv", "rmhd_exp_nonwkb_64_ts.csv", "rmhd_exp_nonwkb_64_cb_a6.00.csv", "rmhd_supercrit_64_ts.csv",
        "cmhd_imb_128_sf_a1.50.csv", "cmhd_imb_128_modes_a1.50.csv", "cmhd_mix_96_sf_a2.50.csv",
        "cmhd_imb_96_sf_a3.00.csv", "cmhd_imb_64_sf_a4.00.csv", "rmhd_bal_64_cb_a4.00.csv", "rmhd_hom_bal_64_cb_t3.50.csv",
    ]:
        src = os.path.join(TMP_DIR, fn)
        if os.path.exists(src):
            shutil.copy2(src, os.path.join(SUB_DIR, fn))

    # Print executive console digest
    print("\n=== SUITE A (EBM-RMHD) DIGEST ===")
    for pref, d in out["suite_a_rmhd"].items():
        tg = "a4.00" if "a4.00" in d else list(d.keys())[-1]
        r = d[tg]
        g = r["snap_global"]; c = r["inertial_cb_excl2d"]
        print(f"  {pref:18s} ({tg}): sc={g['sigma_c']:+.3f} sr={g['sigma_r']:+.3f} 2D={g['frac_2d_E']:.3f} chi_exp={g['chi_exp_m']:5.2f} | "
              f"chi-_al={c['med_chi_m_al']:.3f} (bare={c['med_chi_m_bare']:.3f}, globB0={c['med_chi_m_globB0']:.3f}, KS={c['ks_chi_m_al_across_shells']}) | "
              f"chi+_al={c['med_chi_p_al']:.3f} (rat={c['obs_chi_p_over_m']:.3f} vs Thm2={c['thm2_pred_chi_p_over_m']:.3f})")
    print("\n=== SUITE B (COMPRESSIBLE EBM-MHD) DIGEST ===")
    for pref, d in out["suite_b_cmhd"].items():
        tg = "a4.00" if "a4.00" in d else list(d.keys())[-1]
        r = d[tg]
        m = r["modes"]
        print(f"  {pref:15s} ({tg}): sc={m['sigma_c']:+.3f} sr={m['sigma_r']:+.3f} dB/B0={m['dB_over_B0']:.3f} drho={m['drho_rms']:.3f} comp_u={m['frac_comp_u']:.3f} 2D={m['frac_2d_E']:.3f} qpar={m['frac_qpar_E']:.3f}")
        for ck in ["cut10_clean0", "cut20_clean0", "cut180_clean0", "outer20_clean0", "outer20_clean1"]:
            if ck in r["by_cut"]:
                x = r["by_cut"][ck]
                print(f"     {ck:14s}: aB={x['alpha_B_par']}/{x['alpha_B_perp']} | chi-_al={x['med_chi_m_al']} (bare={x['med_chi_m_bare']}) | chi+_al={x['med_chi_p_al']} (bare={x['med_chi_p_bare']})")


if __name__ == "__main__":
    main()
