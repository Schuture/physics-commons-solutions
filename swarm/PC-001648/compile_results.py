#!/usr/bin/env python3
"""
compile_results.py
Self-contained offline analysis script for PC-001648.
Reads compact simulation outputs from data/ (and optional transverse/longitudinal
diagnostic runs from data/diag/), computes all spectral slope decompositions
(including the exact 4-term decomposition aE = ap + aSdir + dcore + dap and
transverse/longitudinal separation aSact = aQ + dperp), domain/grid/dt convergence
tables, stress-component budgets, and finite-window comparisons, and writes
results_summary.json and summary_table.csv.
"""
import json, os, glob
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
DIAG_DIR = os.path.join(DATA_DIR, "diag")


def load_iso(prefix):
    with open(prefix + "_summary.json") as f:
        s = json.load(f)
    df = pd.read_csv(prefix + "_spectra.csv")
    blks = pd.read_csv(prefix + "_blocks.csv")
    dq = 2.0 * np.pi / s["L"]
    qcol = "q_mean" if "q_mean" in df.columns else "q"
    qm = df[qcol].values.astype(float)
    q = df["q"].values.astype(float)
    corr = (2.0 * np.pi * qm) / (dq * df["n_modes"].values.astype(float))
    df["qm"] = qm
    df["corr"] = corr
    for col in ["E", "E_se", "E_id", "S_tot", "S_tot_se", "S_act", "S_act_se",
                "S_pass", "S_pass_se", "C_ap", "C_ap_se", "S_dir", "S_dS",
                "C_dir_dS", "S_E", "S_a", "S_nu", "S_par", "P_act_q", "P_pass_q"]:
        if col in df.columns:
            df[col + "_iso"] = df[col].values * corr
    if "S_par_iso" in df.columns:
        df["S_Q_iso"] = df["S_act_iso"] + df["S_par_iso"]
        df["f_perp"] = df["S_act_iso"] / np.maximum(df["S_Q_iso"], 1e-300)

    qmap = dict(zip(np.round(q, 8), qm))
    cmap = dict(zip(np.round(q, 8), corr))
    blks["qm"] = np.round(blks["q"], 8).map(qmap)
    blks["corr"] = np.round(blks["q"], 8).map(cmap)
    for col in ["E", "S_tot", "S_act", "S_pass", "C_ap", "S_par"]:
        if col in blks.columns:
            blks[col + "_iso"] = blks[col] * blks["corr"]
    blks["R_ap"] = blks["S_tot_iso"] / np.maximum(blks["S_act_iso"], 1e-300)
    if "S_par_iso" in blks.columns:
        blks["S_Q_iso"] = blks["S_act_iso"] + blks["S_par_iso"]
        blks["f_perp"] = blks["S_act_iso"] / np.maximum(blks["S_Q_iso"], 1e-300)
    return s, df, blks


def bfit(blks, col, lo, hi, min_pts=3):
    vals = []
    for _, g in blks.groupby("block"):
        sub = g[(g["qm"] >= lo) & (g["qm"] <= hi) & (g[col] > 0)]
        if len(sub) < min_pts:
            continue
        vals.append(np.polyfit(np.log(sub["qm"].values), np.log(sub[col].values), 1)[0])
    if not vals:
        return None, None, 0
    vals = np.array(vals)
    se = float(np.std(vals, ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else 0.0
    return float(vals.mean()), se, int(len(vals))


def mean_slope(df, col, lo, hi, min_pts=3):
    sub = df[(df["qm"] >= lo) & (df["qm"] <= hi) & (df[col] > 0)]
    if len(sub) < min_pts:
        return None
    return float(np.polyfit(np.log(sub["qm"].values), np.log(sub[col].values), 1)[0])


def prop_slope(df, lam, lo, hi, min_pts=3):
    sub = df[(df["qm"] >= lo) & (df["qm"] <= hi)]
    if len(sub) < min_pts:
        return None
    qm = sub["qm"].values
    if lam <= 0:
        return -1.0
    P = (qm ** 3) / ((qm ** 2 + lam ** (-2)) ** 2)
    return float(np.polyfit(np.log(qm), np.log(P), 1)[0])


def linear_bend_scales(lam, gamma, lfa, passive=1, K=1.0, zeta=1.0, eta=1.0):
    xi = eta / (lam ** 2) if lam > 0 else 0.0
    qs = np.linspace(1e-4, 5.0, 50000)
    om = (zeta * (1.0 + lfa) * qs ** 2) / (2.0 * (eta * qs ** 2 + xi)) - (K * qs ** 2) / gamma
    if passive:
        om = om - (K * ((1.0 + lfa) ** 2) * qs ** 4) / (4.0 * (eta * qs ** 2 + xi))
    pos = qs[om > 0.0]
    q_cut = float(pos[-1]) if len(pos) > 0 else 0.0
    q_pk = float(qs[np.argmax(om)]) if len(pos) > 0 else 0.0
    return q_pk, q_cut


def window_decomposition(s, df, blks, lo, hi, min_pts=3):
    sub = df[(df["qm"] >= lo) & (df["qm"] <= hi)]
    if len(sub) < min_pts:
        return None
    mE, sE, nb = bfit(blks, "E_iso", lo, hi, min_pts=min_pts)
    mSt, sSt, _ = bfit(blks, "S_tot_iso", lo, hi, min_pts=min_pts)
    mSa, sSa, _ = bfit(blks, "S_act_iso", lo, hi, min_pts=min_pts)
    mR, sR, _ = bfit(blks, "R_ap", lo, hi, min_pts=min_pts)
    ap = prop_slope(df, s["lambda"], lo, hi, min_pts=min_pts)
    qm = sub["qm"].values
    R_ap = sub["S_tot_iso"].values / np.maximum(sub["S_act_iso"].values, 1e-300)
    out = {
        "q_range": [round(float(lo), 4), round(float(hi), 4)],
        "n_shells": int(len(sub)),
        "aE": mE, "sE": sE, "ap": ap,
        "aStot": mSt, "sStot": sSt,
        "aSact": mSa, "sSact": sSa,
        "dap": mR, "sdap": sR,
        "R_ap_lo": float(R_ap[0]),
        "R_ap_mid": float(np.median(R_ap)),
        "R_ap_hi": float(R_ap[-1]),
    }
    if "S_dir_iso" in sub.columns and (sub["S_dir_iso"].values > 0).all():
        aSd = float(np.polyfit(np.log(qm), np.log(sub["S_dir_iso"].values), 1)[0])
        R_core = sub["S_act_iso"].values / np.maximum(sub["S_dir_iso"].values, 1e-300)
        dcore = float(np.polyfit(np.log(qm), np.log(R_core), 1)[0])
        out["aSdir"] = aSd
        out["dcore"] = dcore
        out["R_core_mid"] = float(np.median(R_core))
        out["SdS_over_Sa_mid"] = float(np.median(sub["S_dS_iso"].values / np.maximum(sub["S_act_iso"].values, 1e-300)))
        out["Cds_over_Sa_mid"] = float(np.median(sub["C_dir_dS_iso"].values / np.maximum(sub["S_act_iso"].values, 1e-300)))
    if "S_par_iso" in sub.columns and (sub["S_par_iso"].values > 0).all():
        mSQ, sSQ, _ = bfit(blks, "S_Q_iso", lo, hi, min_pts=min_pts)
        mfp, sfp, _ = bfit(blks, "f_perp", lo, hi, min_pts=min_pts)
        mSpar, sSpar, _ = bfit(blks, "S_par_iso", lo, hi, min_pts=min_pts)
        out["aSQ"] = mSQ; out["sSQ"] = sSQ
        out["aSpar"] = mSpar; out["sSpar"] = sSpar
        out["dperp"] = mfp; out["sdperp"] = sfp
        out["f_perp_lo"] = float(sub["f_perp"].iloc[0])
        out["f_perp_hi"] = float(sub["f_perp"].iloc[-1])
        out["f_perp_max"] = float(sub["f_perp"].max())
    return out


def analyze_run(name, base_dir=DATA_DIR):
    pref = os.path.join(base_dir, name)
    s, df, blks = load_iso(pref)
    lam = s["lambda"]
    dq = 2.0 * np.pi / s["L"]
    qm = df["qm"].values
    E = df["E_iso"].values
    St = df["S_tot_iso"].values
    Sa = df["S_act_iso"].values
    Sp = df["S_pass_iso"].values
    Cap = df["C_ap_iso"].values
    ip = int(np.argmax(E))
    qp = float(qm[ip])
    q2 = 1.5 * dq

    rec = {
        "name": name, "model": s["model"], "N": s["N"], "L": s["L"],
        "dx": s["dx"], "dt": s["dt"], "lambda": lam, "gamma": s["gamma"],
        "C": s["C"], "l_n": s["l_n"], "lfa": s["lambda_fa"], "passive": s["passive"],
        "n_samples": s["n_samples"], "n_blocks": s["n_blocks"],
        "E_kin": s["E_kin_real"], "u_rms": s["u_rms"], "S_mean": s["S_mean"],
        "N_def": s["N_defects_mean"], "l_d": s["l_d"], "charge_err": s["charge_err"],
        "P_act": s["P_act"], "D_visc": s["D_visc"], "D_fric": s["D_fric"], "D_rot": s["D_rot"],
        "parseval_err": s["parseval_rel_err"],
        "stokes_id_err": s["max_stokes_identity_rel_err"],
        "power_err": s["power_balance_rel_err"],
        "qp": qp, "qp_lam": qp * lam if lam > 0 else None, "Ep": float(E[ip]),
    }

    if lam > 0:
        bands = {
            "deep_scr":    (q2, min(0.25 * qp, 0.25 / lam)),
            "screened":    (q2, min(0.35 * qp, 0.35 / lam)),
            "lowq":        (q2, 0.40 * qp),
            "rising":      (q2, 0.65 * qp),
            "near_rise":   (max(q2, 0.35 * qp), 0.75 * qp),
            "coelho_rise": (max(q2, 0.15 * qp), 0.75 * qp),
            "dec_near":    (1.25 * qp, 2.50 * qp),
            "dec_mid":     (1.50 * qp, 4.00 * qp),
            "dec_high":    (2.50 * qp, 6.00 * qp),
        }
    else:
        bands = {
            "wet_low":  (q2, 0.30),
            "wet_mid":  (q2, 0.50),
            "dec_near": (0.35, 1.00),
            "dec_mid":  (0.50, 2.00),
            "dec_high": (1.00, 3.50),
        }

    for tag, (lo, hi) in bands.items():
        mE, sE, nb = bfit(blks, "E_iso", lo, hi)
        mS, sS, _ = bfit(blks, "S_tot_iso", lo, hi)
        mSa, sSa, _ = bfit(blks, "S_act_iso", lo, hi)
        mR, sR, _ = bfit(blks, "R_ap", lo, hi)
        ap = prop_slope(df, lam, lo, hi)
        aSd = mean_slope(df, "S_dir_iso", lo, hi) if "S_dir_iso" in df.columns else None
        aSa_m = mean_slope(df, "S_act_iso", lo, hi)
        dcore = (aSa_m - aSd) if (aSd is not None and aSa_m is not None) else None
        rec[f"aE_{tag}"] = mE; rec[f"sE_{tag}"] = sE
        rec[f"ap_{tag}"] = ap
        rec[f"aS_{tag}"] = mS; rec[f"sS_{tag}"] = sS
        rec[f"aSa_{tag}"] = mSa; rec[f"sSa_{tag}"] = sSa
        rec[f"dap_{tag}"] = mR; rec[f"sdap_{tag}"] = sR
        rec[f"aSdir_{tag}"] = aSd; rec[f"dcore_{tag}"] = dcore

    # Low-q stress plateau & stress ratios (m=2..min(10, floor(0.25*qp/dq)))
    hi_low = max(4.5 * dq, 0.25 * qp)
    lsub = df[(df["qm"] >= q2) & (df["qm"] <= hi_low)]
    if len(lsub) >= 1:
        rec["S0_low"] = float(lsub["S_tot_iso"].mean())
        rec["S0_low_se"] = float(np.sqrt(np.mean(lsub["S_tot_se_iso"].values ** 2) / len(lsub)))
        rec["Sa_frac_low"] = float((lsub["S_act_iso"] / lsub["S_tot_iso"]).mean())
        rec["Sp_frac_low"] = float((lsub["S_pass_iso"] / lsub["S_tot_iso"]).mean())
        rec["Cap_frac_low"] = float((lsub["C_ap_iso"] / lsub["S_tot_iso"]).mean())
        if lam > 0:
            rec["Eq3_low"] = float((lsub["E_iso"] / (lsub["qm"] ** 3)).mean())
            rec["Eq3_pred"] = float(rec["S0_low"] * (lam ** 4) / (s["eta"] ** 2))
    # Peak & high-q (2*qp, 4*qp) stress decomposition (incl. dir/dS and S_E, S_a, S_nu)
    for tag, qtar in [("pk", qp), ("hi2", max(2.0 * qp, 0.90)), ("hi4", min(qm[-3], max(4.0 * qp, 1.80)))]:
        k = int(np.argmin(np.abs(qm - qtar)))
        st = St[k]; sa = Sa[k]
        rec[f"q_{tag}"] = float(qm[k])
        rec[f"St_{tag}"] = float(st)
        rec[f"Sa_f_{tag}"] = float(sa / st)
        rec[f"Sp_f_{tag}"] = float(Sp[k] / st)
        rec[f"Cap_f_{tag}"] = float(Cap[k] / st)
        if sa > 0:
            rec[f"Sdir_f_{tag}"] = float(df["S_dir_iso"].iloc[k] / sa)
            rec[f"SdS_f_{tag}"] = float(df["S_dS_iso"].iloc[k] / sa)
            rec[f"Cds_f_{tag}"] = float(df["C_dir_dS_iso"].iloc[k] / sa)
        if Sp[k] > 0:
            rec[f"SE_f_{tag}"] = float(df["S_E_iso"].iloc[k] / Sp[k])
            rec[f"San_f_{tag}"] = float(df["S_a_iso"].iloc[k] / Sp[k])
            rec[f"Snu_f_{tag}"] = float(df["S_nu_iso"].iloc[k] / Sp[k])
    return rec


def main():
    names = sorted([os.path.basename(f).replace("_summary.json", "")
                    for f in glob.glob(os.path.join(DATA_DIR, "*_summary.json"))])
    recs = [analyze_run(n) for n in names]
    df_all = pd.DataFrame(recs)
    df_all.to_csv(os.path.join(HERE, "summary_table.csv"), index=False)

    # Exact deep-screened fit for flagship L=512 (m=2..9, q in [0.025, 0.115])
    s512, d512, b512 = load_iso(os.path.join(DATA_DIR, "dom_L512_N1024_lam1p5"))
    f_m2_9_E = bfit(b512, "E_iso", 0.020, 0.115)
    f_m2_9_S = bfit(b512, "S_tot_iso", 0.020, 0.115)
    f_m2_9_Sa = bfit(b512, "S_act_iso", 0.020, 0.115)
    f_m2_9_R = bfit(b512, "R_ap", 0.020, 0.115)
    f_m2_9_ap = prop_slope(d512, 1.5, 0.020, 0.115)

    # Exact L=64 low-shell fits (for Table 4.1 footnote reproducibility)
    s64, d64, b64 = load_iso(os.path.join(DATA_DIR, "conv_L64_N128_lam1p5"))
    dq64 = 2.0 * np.pi / s64["L"]
    l64_m1_3_E = bfit(b64, "E_iso", 0.5 * dq64, 3.5 * dq64)
    l64_m1_3_S = bfit(b64, "S_tot_iso", 0.5 * dq64, 3.5 * dq64)
    l64_m2_4_E = bfit(b64, "E_iso", 1.5 * dq64, 4.5 * dq64)
    l64_m2_4_S = bfit(b64, "S_tot_iso", 1.5 * dq64, 4.5 * dq64)

    # Sliding half-decade local slope profile on key runs
    profiles = {}
    for nm in ["dom_L512_N1024_lam1p5", "dom_L256_N512_lam1p0", "bridge_L256_N512_lam6p0",
               "bridge_L256_N512_lam10p0", "phys_L256_N512_lam1p5_lfa0", "phys_L256_N512_lam0p6_g12",
               "wet_bench_L256_angle", "wet_bench_L256_qtensor"]:
        if nm not in names:
            continue
        sn, dn, bn = load_iso(os.path.join(DATA_DIR, nm))
        dq = 2.0 * np.pi / sn["L"]
        lam = sn["lambda"]
        qm = dn["qm"].values
        pts = []
        q_centers = np.geomspace(max(2.2 * dq, 0.03), min(qm[-5], 3.0), 14)
        for qc in q_centers:
            lo, hi = qc / 1.65, qc * 1.65
            if lo < 1.5 * dq:
                continue
            mE, sE, nb = bfit(bn, "E_iso", lo, hi, min_pts=3)
            mS, sS, _ = bfit(bn, "S_tot_iso", lo, hi, min_pts=3)
            mSa, sSa, _ = bfit(bn, "S_act_iso", lo, hi, min_pts=3)
            mR, sR, _ = bfit(bn, "R_ap", lo, hi, min_pts=3)
            ap = prop_slope(dn, lam, lo, hi)
            if nb > 0:
                k = int(np.argmin(np.abs(qm - qc)))
                r_ap = float(dn["S_tot_iso"].iloc[k] / max(dn["S_act_iso"].iloc[k], 1e-300))
                pts.append({
                    "q": round(float(qc), 4),
                    "ql": round(float(qc * lam), 4) if lam > 0 else None,
                    "aE": round(mE, 3), "sE": round(sE, 3),
                    "ap": round(ap, 3),
                    "aS": round(mS, 3), "sS": round(sS, 3),
                    "aSa": round(mSa, 3), "sSa": round(sSa, 3),
                    "dap": round(mR, 3), "sdap": round(sR, 3),
                    "R_ap": round(r_ap, 4),
                })
        profiles[nm] = pts

    # Detailed falling-branch 4-term decomposition across fixed-q and peak-relative windows
    falling_decomp = {}
    fall_runs = [
        "dom_L512_N1024_lam1p5", "conv_L64_N512_lam1p5", "dom_L128_N256_lam1p5",
        "phys_L128_lam1p5_nopass", "dom_L256_N512_lam1p0", "phys_L128_lam1p0_g12",
        "phys_L256_N512_lam0p6_g12", "phys_L256_N512_lam1p5_lfa0",
        "core_L128_N512_C4_lam1p5", "core_L128_N256_C0p25_lam1p5",
        "sweep_L128_lam3p0", "bridge_L256_N512_lam6p0", "bridge_L256_N512_lam10p0",
        "sweep_L128_wet", "wet_bench_L256_qtensor",
    ]
    for nm in fall_runs:
        if nm not in names:
            continue
        sn, dn, bn = load_iso(os.path.join(DATA_DIR, nm))
        qp = float(dn["qm"].values[np.argmax(dn["E_iso"].values)])
        ql_pk, ql_cut = linear_bend_scales(sn["lambda"], sn["gamma"], sn["lambda_fa"], sn["passive"])
        q_adv = float(sn["u_rms"] * sn["gamma"] / sn["K"])
        q_om = float(np.sqrt(0.5 * sn["omega_rms"] * sn["gamma"] / sn["K"]))
        wins = {
            "shoulder_0p35_0p65": (0.35, 0.65),
            "fix_0p55_1p10":      (0.55, 1.10),
            "fix_0p63_1p25":      (0.63, 1.25),
            "fix_0p83_1p67":      (0.83, 1.67),
            "fix_1p25_2p50":      (1.25, 2.50),
        }
        if sn["lambda"] > 0:
            wins["dec_near"] = (1.25 * qp, 2.50 * qp)
            wins["dec_mid"] = (1.50 * qp, 4.00 * qp)
            wins["dec_high"] = (2.50 * qp, 6.00 * qp)
        else:
            wins["dec_near"] = (0.35, 1.00)
            wins["dec_mid"] = (0.50, 2.00)
            wins["dec_high"] = (1.00, 3.50)
        entry = {
            "lambda": sn["lambda"], "gamma": sn["gamma"], "l_n": sn["l_n"],
            "lfa": sn["lambda_fa"], "passive": sn["passive"],
            "qp": round(qp, 4), "u_rms": round(sn["u_rms"], 5),
            "omega_rms": round(sn["omega_rms"], 5),
            "q_lin_pk": round(ql_pk, 4), "q_lin_cut": round(ql_cut, 4),
            "q_adv": round(q_adv, 4), "q_om": round(q_om, 4),
            "D_fric_over_P": round(sn["D_fric"] / max(sn["P_act"], 1e-30), 4),
            "D_visc_over_P": round(sn["D_visc"] / max(sn["P_act"], 1e-30), 4),
            "D_rot_over_P": round(sn["D_rot"] / max(sn["P_act"], 1e-30), 4),
            "windows": {},
        }
        for wtag, (lo, hi) in wins.items():
            wd = window_decomposition(sn, dn, bn, lo, hi, min_pts=3)
            if wd is not None:
                entry["windows"][wtag] = wd
        falling_decomp[nm] = entry

    # Transverse vs longitudinal active-stress & spectral power diagnostics (if data/diag/ present)
    diag_summary = {}
    if os.path.isdir(DIAG_DIR):
        dnames = sorted([os.path.basename(f).replace("_summary.json", "")
                         for f in glob.glob(os.path.join(DIAG_DIR, "*_summary.json"))])
        for dn_name in dnames:
            sd, dfd, bkd = load_iso(os.path.join(DIAG_DIR, dn_name))
            qp = float(dfd["qm"].values[np.argmax(dfd["E_iso"].values)])
            k_pk = int(np.argmax(dfd["E_iso"].values))
            dq_d = 2.0 * np.pi / sd["L"]
            q2_d = 1.5 * dq_d
            wins = {
                "mid_rise_0p12_0p35": (0.12, 0.35),
                "shoulder_0p35_0p65": (0.35, 0.65),
                "fix_0p55_1p10":      (0.55, 1.10),
                "fix_0p63_1p25":      (0.63, 1.25),
                "fix_0p83_1p67":      (0.83, 1.67),
                "fix_1p25_2p50":      (1.25, 2.50),
            }
            if sd["lambda"] > 0:
                wins["screened"] = (q2_d, min(0.35 * qp, 0.35 / sd["lambda"]))
                wins["lowq"] = (q2_d, 0.40 * qp)
                wins["coelho_rise"] = (max(q2_d, 0.15 * qp), 0.75 * qp)
                wins["dec_near"] = (1.25 * qp, 2.50 * qp)
                wins["dec_mid"] = (1.50 * qp, 4.00 * qp)
                wins["dec_high"] = (2.50 * qp, 6.00 * qp)
            phys_d = dfd[dfd["qm"] <= 3.0]
            above_d = phys_d[phys_d["qm"] >= qp]
            hi_low_d = max(4.5 * dq_d, 0.25 * qp)
            lsub_d = dfd[(dfd["qm"] >= q2_d) & (dfd["qm"] <= hi_low_d)]
            s0_low_d = float(lsub_d["S_tot_iso"].mean()) if len(lsub_d) >= 1 else None
            s0_low_se_d = float(np.sqrt(np.mean(lsub_d["S_tot_se_iso"].values ** 2) / len(lsub_d))) if len(lsub_d) >= 1 else None
            q_adv_d = float(sd["u_rms"] * sd["gamma"] / sd["K"])
            _, ql_cut_d = linear_bend_scales(sd["lambda"], sd["gamma"], sd["lambda_fa"], sd["passive"])
            dentry = {
                "model": sd["model"], "lambda": sd["lambda"], "gamma": sd["gamma"],
                "lfa": sd["lambda_fa"], "passive": sd["passive"],
                "N": sd["N"], "L": sd["L"], "dx": sd["dx"], "seed": sd["seed"],
                "E_kin": sd["E_kin_real"], "u_rms": round(sd["u_rms"], 5),
                "q_adv": round(q_adv_d, 4), "q_lin_cut": round(ql_cut_d, 4),
                "N_def": sd["N_defects_mean"],
                "stokes_id_err": sd["max_stokes_identity_rel_err"],
                "S0_low": round(s0_low_d, 4) if s0_low_d is not None else None,
                "S0_low_se": round(s0_low_se_d, 4) if s0_low_se_d is not None else None,
                "qp": round(qp, 4),
                "f_perp_at_qp": round(float(dfd["f_perp"].iloc[k_pk]), 4) if "f_perp" in dfd.columns else None,
                "f_perp_max": round(float(phys_d["f_perp"].max()), 4) if "f_perp" in phys_d.columns else None,
                "q_at_f_perp_max": round(float(phys_d["qm"].iloc[int(np.argmax(phys_d["f_perp"].values))]), 4) if "f_perp" in phys_d.columns else None,
                "f_perp_min_above_qp": round(float(above_d["f_perp"].min()), 4) if ("f_perp" in above_d.columns and len(above_d)) else None,
                "q_at_f_perp_min_above_qp": round(float(above_d["qm"].iloc[int(np.argmin(above_d["f_perp"].values))]), 4) if ("f_perp" in above_d.columns and len(above_d)) else None,
                "windows": {},
            }
            if "P_act_q_iso" in dfd.columns and "P_pass_q_iso" in dfd.columns:
                p_prof = []
                for qc in [0.10, 0.20, 0.30, 0.45, 0.70, 0.90, 1.15, 1.50, 2.00, 2.50]:
                    k = int(np.argmin(np.abs(dfd["qm"].values - qc)))
                    pa = float(dfd["P_act_q_iso"].iloc[k])
                    pp = float(dfd["P_pass_q_iso"].iloc[k])
                    p_prof.append({
                        "q": round(float(dfd["qm"].iloc[k]), 4),
                        "f_perp": round(float(dfd["f_perp"].iloc[k]), 4),
                        "P_act_q": pa, "P_pass_q": pp,
                        "P_pass_over_P_act": round(pp / pa, 4) if abs(pa) > 1e-30 else None,
                    })
                dentry["power_profile"] = p_prof
                qm_d = dfd["qm"].values
                pp_d = dfd["P_pass_q_iso"].values
                crossings = []
                for idx in range(len(qm_d) - 1):
                    if qm_d[idx] > 3.0:
                        break
                    if pp_d[idx] * pp_d[idx + 1] < 0.0:
                        q_x = qm_d[idx] + (qm_d[idx + 1] - qm_d[idx]) * abs(pp_d[idx]) / (abs(pp_d[idx]) + abs(pp_d[idx + 1]))
                        crossings.append({"q": round(float(q_x), 4), "sign": f"{'+' if pp_d[idx] > 0 else '-'}->{'+' if pp_d[idx + 1] > 0 else '-'}"})
                dentry["P_pass_crossings"] = crossings
            for wtag, (lo, hi) in wins.items():
                wd = window_decomposition(sd, dfd, bkd, lo, hi, min_pts=3)
                if wd is not None:
                    dentry["windows"][wtag] = wd
            diag_summary[dn_name] = dentry

    val_path = os.path.join(DATA_DIR, "validation_tests.json")
    val_tests = json.load(open(val_path)) if os.path.exists(val_path) else {}

    out = {
        "n_runs": len(recs),
        "flagship_L512_m2_9": {
            "q_range": [0.0265, 0.1112],
            "ql_range": [0.040, 0.167],
            "aE": f_m2_9_E[0], "sE": f_m2_9_E[1],
            "ap": f_m2_9_ap,
            "aS": f_m2_9_S[0], "sS": f_m2_9_S[1],
            "aSa": f_m2_9_Sa[0], "sSa": f_m2_9_Sa[1],
            "dap": f_m2_9_R[0], "sdap": f_m2_9_R[1],
        },
        "L64_low_shell_fits": {
            "m1_3": {"aE": l64_m1_3_E[0], "sE": l64_m1_3_E[1], "aS": l64_m1_3_S[0], "sS": l64_m1_3_S[1]},
            "m2_4": {"aE": l64_m2_4_E[0], "sE": l64_m2_4_E[1], "aS": l64_m2_4_S[0], "sS": l64_m2_4_S[1]},
        },
        "validation_tests": val_tests,
        "runs": recs,
        "running_slope_profiles": profiles,
        "falling_branch_decomposition": falling_decomp,
        "transverse_longitudinal_diagnostics": diag_summary,
    }
    with open(os.path.join(HERE, "results_summary.json"), "w") as f:
        json.dump(out, f, indent=2)

    print(f"Compiled {len(recs)} runs (+ {len(diag_summary)} diag runs) -> results_summary.json, summary_table.csv")
    print(f"FLAGSHIP L=512 (m=2..9, q in [0.0265, 0.1112]): aE={f_m2_9_E[0]:+.3f}±{f_m2_9_E[1]:.3f} = ap({f_m2_9_ap:+.3f}) + aS({f_m2_9_S[0]:+.3f}±{f_m2_9_S[1]:.3f})")
    print("\n=== ALL RUNS SUMMARY ===")
    for r in recs:
        a_scr = f"{r.get('aE_screened'):+.3f}±{r.get('sE_screened'):.3f}" if r.get('aE_screened') is not None else "   ---     "
        a_low = f"{r.get('aE_lowq'):+.3f}±{r.get('sE_lowq'):.3f}" if r.get('aE_lowq') is not None else (f"{r.get('aE_wet_low'):+.3f}±{r.get('sE_wet_low'):.3f}" if r.get('aE_wet_low') is not None else "   ---     ")
        a_cr = f"{r.get('aE_coelho_rise'):+.3f}±{r.get('sE_coelho_rise'):.3f}" if r.get('aE_coelho_rise') is not None else "   ---     "
        a_dn = f"{r.get('aE_dec_near'):+.3f}±{r.get('sE_dec_near'):.3f}" if r.get('aE_dec_near') is not None else "   ---     "
        a_dm = f"{r.get('aE_dec_mid'):+.3f}±{r.get('sE_dec_mid'):.3f}" if r.get('aE_dec_mid') is not None else "   ---     "
        print(f"{r['name']:28s} | L={r['L']:3.0f} N={r['N']:4d} lam={r['lambda']:5.2f} g={r['gamma']:4.1f} C={r['C']:4.2f} lfa={r['lfa']:.1f} | "
              f"E={r['E_kin']:.3e} Nd={r['N_def']:6.1f} qp={r['qp']:.3f} | scr={a_scr} low={a_low} cr={a_cr} dn={a_dn} dm={a_dm}")

    print("\n=== FALLING-BRANCH 4-TERM DECOMPOSITION (aE = ap + aSdir + dcore + dap) ===")
    for nm in ["dom_L512_N1024_lam1p5", "conv_L64_N512_lam1p5", "phys_L128_lam1p5_nopass",
               "dom_L256_N512_lam1p0", "phys_L256_N512_lam0p6_g12",
               "core_L128_N512_C4_lam1p5", "core_L128_N256_C0p25_lam1p5"]:
        if nm not in falling_decomp:
            continue
        fd = falling_decomp[nm]
        print(f"-- {nm} (lam={fd['lambda']}, l_n={fd['l_n']}, qp={fd['qp']}, q_lin_cut={fd['q_lin_cut']}) --")
        for wtag in ["dec_near", "dec_mid", "dec_high", "fix_0p63_1p25", "fix_0p83_1p67", "fix_1p25_2p50"]:
            w = fd["windows"].get(wtag)
            if not w:
                continue
            print(f"  {wtag:14s} {str(w['q_range']):16s} | aE={w['aE']:+.3f}±{w['sE']:.3f} = ap({w['ap']:+.3f}) + "
                  f"aSact({w['aSact']:+.3f}±{w['sSact']:.3f} [dir={w.get('aSdir',np.nan):+.2f}, dcore={w.get('dcore',np.nan):+.2f}]) + "
                  f"dap({w['dap']:+.3f}±{w['sdap']:.3f}) -> aStot={w['aStot']:+.3f}")

    if diag_summary:
        print("\n=== TRANSVERSE / LONGITUDINAL DIAGNOSTICS (aSact = aQ + dperp) ===")
        for nm, dd in diag_summary.items():
            print(f"-- {nm} (lam={dd['lambda']}, pass={dd['passive']}, qp={dd['qp']}, f_perp@qp={dd['f_perp_at_qp']}, max={dd['f_perp_max']}@{dd['q_at_f_perp_max']}, min>{dd['qp']}={dd['f_perp_min_above_qp']}@{dd['q_at_f_perp_min_above_qp']}) --")
            for wtag in ["fix_0p55_1p10", "fix_0p63_1p25", "fix_0p83_1p67", "fix_1p25_2p50"]:
                w = dd["windows"].get(wtag)
                if not w or "aSQ" not in w:
                    continue
                print(f"  {wtag:14s}: aSact={w['aSact']:+.3f}±{w['sSact']:.3f} = aQ({w['aSQ']:+.3f}±{w['sSQ']:.3f}) + dperp({w['dperp']:+.3f}±{w['sdperp']:.3f}) "
                      f"[f_perp {w['f_perp_lo']:.3f}->{w['f_perp_hi']:.3f}] | dap={w['dap']:+.3f}±{w['sdap']:.3f}")


if __name__ == "__main__":
    main()
