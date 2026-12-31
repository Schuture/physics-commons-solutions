#!/usr/bin/env python3
"""
analyze_spectra.py
Comprehensive spectral, stress-correlation, propagator-crossover, and convergence
analysis for PC-001648 (2D incompressible frictional active nematic turbulence).
"""
import json, os, sys
import numpy as np
import pandas as pd

def load_run_iso(prefix):
    with open(prefix + "_summary.json") as f:
        summ = json.load(f)
    spec = pd.read_csv(prefix + "_spectra.csv")
    blks = pd.read_csv(prefix + "_blocks.csv")
    ts_path = prefix + "_timeseries.csv"
    ts = pd.read_csv(ts_path) if os.path.exists(ts_path) else None

    dq = 2.0 * np.pi / summ["L"]
    qcol = "q_mean" if "q_mean" in spec.columns else "q"
    qm = spec[qcol].values.astype(float)
    q  = spec["q"].values.astype(float)
    # Exact continuum-normalized radial shell spectrum removing 2D square-lattice count jitter
    corr = (2.0 * np.pi * qm) / (dq * spec["n_modes"].values.astype(float))

    out = spec.copy()
    out["qm"] = qm
    out["corr"] = corr
    for col in ["E", "E_se", "E_id", "S_tot", "S_tot_se", "S_act", "S_act_se",
                "S_pass", "S_pass_se", "C_ap", "C_ap_se", "S_dir", "S_dS",
                "C_dir_dS", "S_E", "S_a", "S_nu", "S_par", "P_act_q", "P_pass_q"]:
        if col in out.columns:
            out[col + "_iso"] = out[col].values * corr

    qmap = dict(zip(np.round(q, 8), qm))
    cmap = dict(zip(np.round(q, 8), corr))
    blks["qm"] = np.round(blks["q"], 8).map(qmap)
    blks["corr"] = np.round(blks["q"], 8).map(cmap)
    for col in ["E", "S_tot", "S_act", "S_pass", "C_ap", "S_par"]:
        if col in blks.columns:
            blks[col + "_iso"] = blks[col] * blks["corr"]
    blks["R_ap"] = blks["S_tot_iso"] / np.maximum(blks["S_act_iso"], 1e-300)

    return summ, out, blks, ts

def alpha_prop_exact(q, lam):
    q = np.asarray(q, dtype=float)
    if lam <= 0:
        return -np.ones_like(q)
    ql2 = (q * lam) ** 2
    return 3.0 - 4.0 * ql2 / (1.0 + ql2)

def block_power_fit(blks, col, qmin, qmax, min_pts=3):
    """Per-block OLS log-log slope + standard error across contiguous time blocks."""
    vals = []
    for _, g in blks.groupby("block"):
        sub = g[(g["qm"] >= qmin) & (g["qm"] <= qmax) & (g[col] > 0)]
        if len(sub) < min_pts:
            continue
        x = np.log(sub["qm"].values)
        y = np.log(sub[col].values)
        m, _ = np.polyfit(x, y, 1)
        vals.append(m)
    if not vals:
        return np.nan, np.nan, 0
    vals = np.array(vals)
    se = float(np.std(vals, ddof=1) / np.sqrt(len(vals))) if len(vals) > 1 else 0.0
    return float(np.mean(vals)), se, len(vals)

def block_prop_mean(spec, lam, qmin, qmax):
    """Exact log-log slope of the propagator P(q) = q^3 / (q^2 + lam^-2)^2 over the exact same q grid."""
    sub = spec[(spec["qm"] >= qmin) & (spec["qm"] <= qmax)]
    if len(sub) < 3:
        return np.nan
    qm = sub["qm"].values
    if lam <= 0:
        return -1.0
    P = (qm ** 3) / ((qm ** 2 + lam ** (-2)) ** 2)
    m, _ = np.polyfit(np.log(qm), np.log(P), 1)
    return float(m)

def summarize_run(prefix, verbose=True):
    summ, spec, blks, ts = load_run_iso(prefix)
    lam = summ["lambda"]
    dq = 2.0 * np.pi / summ["L"]
    qm = spec["qm"].values
    E = spec["E_iso"].values
    St = spec["S_tot_iso"].values
    Sa = spec["S_act_iso"].values
    Sp = spec["S_pass_iso"].values
    Cap = spec["C_ap_iso"].values

    ip = int(np.argmax(E))
    qp = float(qm[ip])
    Ep = float(E[ip])

    # Exact stationary half-split check (if timeseries CSV is present)
    if ts is not None:
        ts_p = ts[ts["t"] >= summ["t_burn"]]
        mid = len(ts_p) // 2
        drift_E = (ts_p["E_kin"].iloc[mid:].mean() - ts_p["E_kin"].iloc[:mid].mean()) / (ts_p["E_kin"].mean() + 1e-30) if mid > 2 else 0.0
    else:
        drift_E = np.nan

    rec = {
        "name": os.path.basename(prefix),
        "model": summ["model"],
        "N": summ["N"], "L": summ["L"], "dx": summ["dx"], "dt": summ["dt"],
        "lambda": lam, "gamma": summ["gamma"], "C": summ["C"], "l_n": summ["l_n"],
        "lfa": summ["lambda_fa"], "passive": summ["passive"],
        "E_kin": summ["E_kin_real"], "u_rms": summ["u_rms"],
        "N_def": summ["N_defects_mean"], "l_d": summ["l_d"],
        "qp": qp, "qp_lam": qp * lam if lam > 0 else np.nan, "Ep": Ep,
        "parseval_err": summ["parseval_rel_err"],
        "stokes_id_err": summ["max_stokes_identity_rel_err"],
        "power_err": summ["power_balance_rel_err"],
        "drift_E_pct": 100.0 * drift_E,
    }

    q2 = 1.5 * dq  # exclude m=1 square-lattice bin
    if lam > 0:
        bands = {
            "screened":  (q2, min(0.35 * qp, 0.35 / lam)),
            "lowq":      (q2, 0.40 * qp),
            "rising":    (q2, 0.65 * qp),
            "near_rise": (max(q2, 0.35 * qp), 0.75 * qp),
            "dec_near":  (1.25 * qp, 2.50 * qp),
            "dec_mid":   (1.50 * qp, 4.00 * qp),
            "dec_high":  (2.50 * qp, 6.00 * qp),
        }
    else:
        bands = {
            "wet_low":   (q2, 0.45),
            "dec_near":  (0.35, 1.00),
            "dec_mid":   (0.50, 2.00),
            "dec_high":  (1.00, 3.50),
        }

    for tag, (lo, hi) in bands.items():
        mE, sE, nb = block_power_fit(blks, "E_iso", lo, hi)
        mS, sS, _  = block_power_fit(blks, "S_tot_iso", lo, hi)
        mSa, sSa, _ = block_power_fit(blks, "S_act_iso", lo, hi)
        mR, sR, _ = block_power_fit(blks, "R_ap", lo, hi)
        ap = block_prop_mean(spec, lam, lo, hi)
        rec[f"aE_{tag}"] = mE; rec[f"sE_{tag}"] = sE
        rec[f"ap_{tag}"] = ap
        rec[f"aS_{tag}"] = mS; rec[f"sS_{tag}"] = sS
        rec[f"aSa_{tag}"] = mSa; rec[f"sSa_{tag}"] = sSa
        rec[f"dap_{tag}"] = mR; rec[f"sdap_{tag}"] = sR

    # Low-q plateau S0 (average over lowest valid shells m=2..5)
    low_slice = spec[(spec["qm"] >= q2) & (spec["qm"] <= max(4.5 * dq, 0.25 * qp))]
    rec["S0_low"] = float(low_slice["S_tot_iso"].mean()) if len(low_slice) else np.nan
    rec["Sa_frac_low"] = float((low_slice["S_act_iso"] / low_slice["S_tot_iso"]).mean()) if len(low_slice) else np.nan
    rec["Cap_frac_low"] = float((low_slice["C_ap_iso"] / low_slice["S_tot_iso"]).mean()) if len(low_slice) else np.nan

    # High-q (2*qp) stress fractions
    k_hi = int(np.argmin(np.abs(qm - max(2.0 * qp, 0.9))))
    rec["q_hi_ref"] = float(qm[k_hi])
    rec["Sa_frac_hi"] = float(Sa[k_hi] / St[k_hi])
    rec["Sp_frac_hi"] = float(Sp[k_hi] / St[k_hi])
    rec["Cap_frac_hi"] = float(Cap[k_hi] / St[k_hi])
    if "S_dir_iso" in spec.columns and Sa[k_hi] > 0:
        rec["Sdir_frac_hi"] = float(spec["S_dir_iso"].iloc[k_hi] / Sa[k_hi])
        rec["SdS_frac_hi"]  = float(spec["S_dS_iso"].iloc[k_hi] / Sa[k_hi])

    if verbose:
        print(f"{rec['name']:26s} | L={rec['L']:5.0f} N={rec['N']:4d} lam={lam:5.2f} g={rec['gamma']:4.1f} lfa={rec['lfa']:.1f} C={rec['C']:.2f} "
              f"| E={rec['E_kin']:.3e} Ndef={rec['N_def']:6.1f} qp={qp:.3f} (qpl={rec['qp_lam']:.2f})")
        for tag in bands:
            if not np.isnan(rec[f"aE_{tag}"]):
                print(f"    {tag:10s}: aE={rec[f'aE_{tag}']:+.3f}±{rec[f'sE_{tag}']:.3f} = "
                      f"ap({rec[f'ap_{tag}']:+.3f}) + aSact({rec[f'aSa_{tag}']:+.3f}±{rec[f'sSa_{tag}']:.3f}) "
                      f"+ dap({rec[f'dap_{tag}']:+.3f}±{rec[f'sdap_{tag}']:.3f}) [aS={rec[f'aS_{tag}']:+.3f}±{rec[f'sS_{tag}']:.3f}]")
        print(f"    Low-q S0={rec['S0_low']:.3f} (act={rec['Sa_frac_low']:.2f}, cross={rec['Cap_frac_low']:+.2f}) | "
              f"High-q (q={rec['q_hi_ref']:.2f}): act={rec['Sa_frac_hi']:.2f}, pass={rec['Sp_frac_hi']:.2f}, cross={rec['Cap_frac_hi']:+.2f}")
    return rec

if __name__ == "__main__":
    recs = [summarize_run(p) for p in sys.argv[1:] if os.path.exists(p + "_summary.json")]
    if len(recs) > 1 and os.environ.get("SAVE_CSV"):
        pd.DataFrame(recs).to_csv(os.environ["SAVE_CSV"], index=False)
