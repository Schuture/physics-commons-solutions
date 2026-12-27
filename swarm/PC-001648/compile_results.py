#!/usr/bin/env python3
"""
compile_results.py
Self-contained offline analysis script for PC-001648.
Reads compact simulation outputs from submission/PC-001648/data/ (or .tmp/PC-001648/),
computes all spectral slope decompositions, domain/grid/dt convergence tables,
stress-component budgets, and Coelho-regime finite-window comparisons,
and writes results_summary.json and summary_table.csv.
"""
import json, os, glob, subprocess, sys
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")

def load_iso(prefix):
    with open(prefix + "_summary.json") as f:
        s = json.load(f)
    df = pd.read_csv(prefix + "_spectra.csv")
    blks = pd.read_csv(prefix + "_blocks.csv")
    dq = 2.0 * np.pi / s["L"]
    qcol = "q_mean" if "q_mean" in df.columns else "q"
    qm = df[qcol].values.astype(float)
    q  = df["q"].values.astype(float)
    corr = (2.0 * np.pi * qm) / (dq * df["n_modes"].values.astype(float))
    df["qm"] = qm
    df["corr"] = corr
    for col in ["E", "E_se", "E_id", "S_tot", "S_tot_se", "S_act", "S_act_se",
                "S_pass", "S_pass_se", "C_ap", "C_ap_se", "S_dir", "S_dS",
                "C_dir_dS", "S_E", "S_a", "S_nu"]:
        if col in df.columns:
            df[col + "_iso"] = df[col].values * corr
    qmap = dict(zip(np.round(q, 8), qm))
    cmap = dict(zip(np.round(q, 8), corr))
    blks["qm"] = np.round(blks["q"], 8).map(qmap)
    blks["corr"] = np.round(blks["q"], 8).map(cmap)
    for col in ["E", "S_tot", "S_act", "S_pass", "C_ap"]:
        blks[col + "_iso"] = blks[col] * blks["corr"]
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

def prop_slope(df, lam, lo, hi):
    sub = df[(df["qm"] >= lo) & (df["qm"] <= hi)]
    if len(sub) < 3:
        return None
    qm = sub["qm"].values
    if lam <= 0:
        return -1.0
    P = (qm ** 3) / ((qm ** 2 + lam ** (-2)) ** 2)
    return float(np.polyfit(np.log(qm), np.log(P), 1)[0])

def analyze_run(name):
    pref = os.path.join(DATA_DIR, name)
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
            "deep_scr":  (q2, min(0.25 * qp, 0.25 / lam)),
            "screened":  (q2, min(0.35 * qp, 0.35 / lam)),
            "lowq":      (q2, 0.40 * qp),
            "rising":    (q2, 0.65 * qp),
            "near_rise": (max(q2, 0.35 * qp), 0.75 * qp),
            "coelho_rise": (max(q2, 0.15 * qp), 0.75 * qp),
            "dec_near":  (1.25 * qp, 2.50 * qp),
            "dec_mid":   (1.50 * qp, 4.00 * qp),
            "dec_high":  (2.50 * qp, 6.00 * qp),
        }
    else:
        bands = {
            "wet_low":   (q2, 0.30),
            "wet_mid":   (q2, 0.50),
            "dec_near":  (0.35, 1.00),
            "dec_mid":   (0.50, 2.00),
            "dec_high":  (1.00, 3.50),
        }

    for tag, (lo, hi) in bands.items():
        mE, sE, nb = bfit(blks, "E_iso", lo, hi)
        mS, sS, _  = bfit(blks, "S_tot_iso", lo, hi)
        mSa, sSa, _ = bfit(blks, "S_act_iso", lo, hi)
        ap = prop_slope(df, lam, lo, hi)
        rec[f"aE_{tag}"] = mE; rec[f"sE_{tag}"] = sE
        rec[f"ap_{tag}"] = ap
        rec[f"aS_{tag}"] = mS; rec[f"sS_{tag}"] = sS
        rec[f"aSa_{tag}"] = mSa

    # Low-q stress plateau & stress ratios (m=2..min(10, floor(0.25*qp/dq)))
    hi_low = max(4.5 * dq, 0.25 * qp)
    lsub = df[(df["qm"] >= q2) & (df["qm"] <= hi_low)]
    if len(lsub) >= 1:
        rec["S0_low"] = float(lsub["S_tot_iso"].mean())
        rec["S0_low_se"] = float(np.sqrt(np.mean(lsub["S_tot_se_iso"].values**2) / len(lsub)))
        rec["Sa_frac_low"] = float((lsub["S_act_iso"] / lsub["S_tot_iso"]).mean())
        rec["Sp_frac_low"] = float((lsub["S_pass_iso"] / lsub["S_tot_iso"]).mean())
        rec["Cap_frac_low"] = float((lsub["C_ap_iso"] / lsub["S_tot_iso"]).mean())
        if lam > 0:
            rec["Eq3_low"] = float((lsub["E_iso"] / (lsub["qm"]**3)).mean())
            rec["Eq3_pred"] = float(rec["S0_low"] * (lam**4) / (s["eta"]**2))
    # Peak & high-q (2*qp) stress decomposition (incl. dir/dS and S_E, S_a, S_nu)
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
            rec[f"SdS_f_{tag}"]  = float(df["S_dS_iso"].iloc[k] / sa)
            rec[f"Cds_f_{tag}"]  = float(df["C_dir_dS_iso"].iloc[k] / sa)
        if Sp[k] > 0:
            rec[f"SE_f_{tag}"]  = float(df["S_E_iso"].iloc[k] / Sp[k])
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
    f_m2_9_ap = prop_slope(d512, 1.5, 0.020, 0.115)
    # Sliding half-decade local slope profile on L=512 (lam=1.5), bridge L=256 (lam=6, 10), lam=1.0 (L=256), lam=0.6 (g=12, L=256)
    profiles = {}
    for nm in ["dom_L512_N1024_lam1p5", "dom_L256_N512_lam1p0", "bridge_L256_N512_lam6p0",
               "bridge_L256_N512_lam10p0", "phys_L256_N512_lam1p5_lfa0", "phys_L256_N512_lam0p6_g12",
               "wet_bench_L256_angle", "wet_bench_L256_qtensor"]:
        if nm not in names: continue
        sn, dn, bn = load_iso(os.path.join(DATA_DIR, nm))
        dq = 2.0 * np.pi / sn["L"]
        lam = sn["lambda"]
        qm = dn["qm"].values
        pts = []
        # evaluate on logarithmically spaced q centers
        q_centers = np.geomspace(max(2.2 * dq, 0.03), min(qm[-5], 3.0), 14)
        for qc in q_centers:
            lo, hi = qc / 1.65, qc * 1.65
            if lo < 1.5 * dq: continue
            mE, sE, nb = bfit(bn, "E_iso", lo, hi, min_pts=3)
            mS, sS, _  = bfit(bn, "S_tot_iso", lo, hi, min_pts=3)
            ap = prop_slope(dn, lam, lo, hi)
            if nb > 0:
                pts.append({"q": round(float(qc), 4), "ql": round(float(qc*lam), 4) if lam>0 else None,
                            "aE": round(mE, 3), "sE": round(sE, 3), "ap": round(ap, 3), "aS": round(mS, 3), "sS": round(sS, 3)})
        profiles[nm] = pts

    # Include validation tests if present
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
        },
        "validation_tests": val_tests,
        "runs": recs,
        "running_slope_profiles": profiles,
    }
    with open(os.path.join(HERE, "results_summary.json"), "w") as f:
        json.dump(out, f, indent=2)

    # Print crisp tables
    print(f"Compiled {len(recs)} runs -> results_summary.json, summary_table.csv")
    print(f"FLAGSHIP L=512 (m=2..9, q in [0.0265, 0.1112]): aE={f_m2_9_E[0]:+.3f}±{f_m2_9_E[1]:.3f} = ap({f_m2_9_ap:+.3f}) + aS({f_m2_9_S[0]:+.3f}±{f_m2_9_S[1]:.3f})")
    print("\n=== ALL RUNS SUMMARY ===")
    for r in recs:
        a_scr = f"{r.get('aE_screened'):+.3f}±{r.get('sE_screened'):.3f}" if r.get('aE_screened') is not None else "   ---     "
        a_low = f"{r.get('aE_lowq'):+.3f}±{r.get('sE_lowq'):.3f}" if r.get('aE_lowq') is not None else (f"{r.get('aE_wet_low'):+.3f}±{r.get('sE_wet_low'):.3f}" if r.get('aE_wet_low') is not None else "   ---     ")
        a_cr  = f"{r.get('aE_coelho_rise'):+.3f}±{r.get('sE_coelho_rise'):.3f}" if r.get('aE_coelho_rise') is not None else "   ---     "
        a_dn  = f"{r.get('aE_dec_near'):+.3f}±{r.get('sE_dec_near'):.3f}" if r.get('aE_dec_near') is not None else "   ---     "
        a_dm  = f"{r.get('aE_dec_mid'):+.3f}±{r.get('sE_dec_mid'):.3f}" if r.get('aE_dec_mid') is not None else "   ---     "
        print(f"{r['name']:28s} | L={r['L']:3.0f} N={r['N']:4d} lam={r['lambda']:5.2f} g={r['gamma']:4.1f} C={r['C']:4.2f} lfa={r['lfa']:.1f} | "
              f"E={r['E_kin']:.3e} Nd={r['N_def']:6.1f} qp={r['qp']:.3f} | scr={a_scr} low={a_low} cr={a_cr} dn={a_dn} dm={a_dm}")

    print("\n=== RUNNING SLOPE PROFILES ===")
    for nm, pts in profiles.items():
        print(f"-- {nm} --")
        for p in pts:
            print(f"  q={p['q']:.4f} ql={str(p['ql']):>6s} | aE={p['aE']:+.3f}±{p['sE']:.3f} = ap({p['ap']:+.3f}) + aS({p['aS']:+.3f}±{p['sS']:.3f})")

    print("\n=== STRESS COMPONENT BREAKDOWN (SELECTED KEY RUNS) ===")
    for r in recs:
        if r["name"] in ["dom_L512_N1024_lam1p5", "dom_L256_N512_lam1p0", "bridge_L256_N512_lam6p0",
                         "bridge_L256_N512_lam10p0", "phys_L256_N512_lam0p6_g12", "phys_L256_N512_lam1p5_lfa0",
                         "core_L128_N256_C0p25_lam1p5", "core_L128_N512_C4_lam1p5", "wet_bench_L256_qtensor", "wet_bench_L256_angle"]:
            print(f"  {r['name']:28s} | low: S0={r.get('S0_low',np.nan):.3f} act={r.get('Sa_frac_low',np.nan):.2f} cross={r.get('Cap_frac_low',np.nan):+.2f} | "
                  f"pk(q={r['q_pk']:.2f}): act={r['Sa_f_pk']:.2f} cross={r['Cap_f_pk']:+.2f} dir/act={r.get('Sdir_f_pk',np.nan):.2f} dS/act={r.get('SdS_f_pk',np.nan):.3f} | "
                  f"hi2(q={r['q_hi2']:.2f}): act={r['Sa_f_hi2']:.2f} pass={r['Sp_f_hi2']:.2f} cross={r['Cap_f_hi2']:+.2f} "
                  f"(E={r.get('SE_f_hi2',np.nan):.2f}, a={r.get('San_f_hi2',np.nan):.2f}, nu={r.get('Snu_f_hi2',np.nan):.2f}) dir/act={r.get('Sdir_f_hi2',np.nan):.2f} dS/act={r.get('SdS_f_hi2',np.nan):.3f}")

if __name__ == "__main__":
    main()
