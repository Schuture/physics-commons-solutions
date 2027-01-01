#!/usr/bin/env python3
"""
Direct Matched-Parameter 3D MHD DNS vs Isotropic EDQNM Confrontation & Convergence Analysis
for PC-004597.

Reads (from DNS_TMP_DIR and this script's directory):
  - ${DNS_TMP_DIR:-.tmp/PC-004597}/dns_*_ts.csv and dns_*_spectra.json
  - edqnm_dns_matched.json
  - dns_validation.json

Writes (to this script's directory):
  - dns_summary.csv
  - dns_edqnm_comparison.json
"""
import csv
import glob
import json
import os
import numpy as np
import pandas as pd

SUB_DIR = os.path.dirname(os.path.abspath(__file__))
TMP_DIR = os.environ.get("DNS_TMP_DIR", ".tmp/PC-004597")

# Exact run metadata fallback for early-time convergence runs that do not write a final spectra JSON
FALLBACK_META = {
    "dns_128_pm4": {"N": 128, "nu": 0.016, "eta": 0.004, "dt": 0.0028, "kdeal": 42},
}


def analyze_dns_run(name, ts_path, spec_path):
    df = pd.read_csv(ts_path)
    spec = {}
    if os.path.exists(spec_path):
        try:
            spec = json.load(open(spec_path))
        except Exception:
            spec = {}
    meta = FALLBACK_META.get(name, {})
    t = df["t"].to_numpy()
    t_rel = t - t[0]
    EK = df["EK"].to_numpy()
    EM = df["EM"].to_numpy()
    chi = df["chi"].to_numpy()
    zeta = df["zeta"].to_numpy()
    eps_V = df["eps_V"].to_numpy()
    eps_M = df["eps_M"].to_numpy()
    nu = float(spec.get("nu", meta.get("nu", np.nan)))
    eta = float(spec.get("eta", meta.get("eta", np.nan)))
    Pm = nu / eta if (np.isfinite(nu) and np.isfinite(eta)) else np.nan
    N = int(spec.get("N", meta.get("N", 0)))
    dt = float(spec.get("dt", meta.get("dt", np.nan)))
    kdeal = int(spec.get("kdeal", meta.get("kdeal", N // 3)))
    k_nu = (1.0 / (nu ** 3)) ** 0.25 if nu > 0 else np.nan
    k_eta = k_nu * np.sqrt(Pm) if Pm >= 1.0 else (1.0 / (eta ** 3)) ** 0.25

    # Saturated/late state: average over final 20% of run (or after chi reaches > 0.85 * max(chi))
    chi_max = float(np.max(chi))
    EM_max = float(np.max(EM))
    n_tail = max(4, len(t) // 5)
    EK_late = float(np.mean(EK[-n_tail:]))
    EM_late = float(np.mean(EM[-n_tail:]))
    chi_late = float(np.mean(chi[-n_tail:]))
    Re_late = float(np.mean(df["Re"].to_numpy()[-n_tail:]))
    Rm_late = float(np.mean(df["Rm"].to_numpy()[-n_tail:]))
    kM_kV_late = float(np.mean((df["k_M"] / df["k_V"]).to_numpy()[-n_tail:]))
    epsM_frac_late = float(np.mean((eps_M / (eps_V + eps_M))[-n_tail:]))

    # Nonlinear growth phase: EM in [0.08, 0.70] * EM_max (or chi in [0.02, 0.22])
    # Report BOTH linear OLS slope of EM(t) and mean instantaneous zeta = (T_ub - eps_M)/eps_in!
    nl_lo = max(0.02, 0.10 * EM_max)
    nl_hi = min(0.75 * EM_max, max(nl_lo * 2.5, 0.70 * EM_max))
    nl = (EM >= nl_lo) & (EM <= nl_hi)
    # Keep only the rising segment up to peak EM
    i_peak = int(np.argmax(EM))
    nl = nl & (np.arange(len(EM)) <= i_peak)
    if np.sum(nl) >= 4:
        coef = np.polyfit(t_rel[nl], EM[nl], 1)
        zeta_lin = float(coef[0])
        y_hat = np.polyval(coef, t_rel[nl])
        r2_lin = float(1.0 - np.sum((EM[nl] - y_hat) ** 2) / (np.sum((EM[nl] - np.mean(EM[nl])) ** 2) + 1e-30))
        zeta_mean_nl = float(np.mean(zeta[nl]))
        zeta_peak = float(np.max(zeta[:i_peak + 1]))
    else:
        zeta_lin = r2_lin = zeta_mean_nl = zeta_peak = np.nan

    # Also measure fixed-window [t_rel in 4..12] EM(10) and slope for exact grid/dt convergence!
    em_t10 = float(np.interp(10.0, t_rel, EM)) if t_rel[-1] >= 10.0 else np.nan
    em_t14 = float(np.interp(14.0, t_rel, EM)) if t_rel[-1] >= 14.0 else np.nan
    chi_t14 = float(np.interp(14.0, t_rel, chi)) if t_rel[-1] >= 14.0 else np.nan

    # Kinematic growth rate (early EM in [2e-3, 2e-2])
    kin = (EM >= 2.5e-3) & (EM <= 3.0e-2) & (np.arange(len(EM)) <= i_peak)
    if np.sum(kin) >= 3:
        gamma_kin = float(np.polyfit(t_rel[kin], np.log(EM[kin]), 1)[0])
    else:
        gamma_kin = np.nan

    # Folded-field geometry during (a) kinematic/early-NL (chi in [0.005, 0.05]),
    # (b) mid nonlinear growth (nl mask), and (c) late/saturated (final 25%)
    def geom_stats(mask):
        sub = df[mask].dropna(subset=["fold_ratio"])
        if len(sub) == 0:
            return {}
        return {
            "n": int(len(sub)),
            "k_par": round(float(sub["k_par"].mean()), 3),
            "k_BxJ": round(float(sub["k_BxJ"].mean()), 3),
            "k_BdJ": round(float(sub["k_BdJ"].mean()), 3),
            "k_rms_b": round(float(sub["k_rms_b"].mean()), 3),
            "k_stretch": round(float(sub["k_stretch"].mean()), 3),
            "k_M": round(float(sub["k_M"].mean()), 3),
            "k_str_over_k_M": round(float((sub["k_stretch"] / sub["k_M"]).mean()), 4),
            "k_par_over_k_str": round(float((sub["k_par"] / sub["k_stretch"]).mean()), 4),
            "fold_ratio": round(float(sub["fold_ratio"].mean()), 4),
            "fold_ratio_max": round(float(sub["fold_ratio"].max()), 4),
            "rho_kB": round(float(sub["rho_kB"].mean()), 4),
            "slope_kB": round(float(sub["slope_kB"].mean()), 4),
            "kurt_B": round(float(sub["kurt_B"].mean()), 3),
        }

    g_kin = geom_stats((chi >= 0.004) & (chi <= 0.06))
    g_nl = geom_stats(nl)
    g_late = geom_stats(np.arange(len(df)) >= len(df) - n_tail)

    # Extract midpoint spectral flux drop if available in snapshots
    snaps = spec.get("snapshots", [])
    mid_snap = None
    for sn in snaps:
        if sn.get("tag") in (2, 1):
            mid_snap = sn
            if sn.get("tag") == 2:
                break
    flux_info = {}
    if mid_snap:
        PiK = np.array(mid_snap["PiK_k"])
        Pit = np.array(mid_snap["Pitot_k"])
        Tbu = np.array(mid_snap["Tbu_k"])
        Tind = np.array(mid_snap["Tind_k"])
        ks = np.arange(1, len(PiK) + 1, dtype=float)
        # Peak total flux around k = 3..4 vs flux at k = 8..10
        flux_info = {
            "snap_t": mid_snap["t"], "snap_chi": mid_snap["chi"],
            "Pi_tot_max": round(float(np.max(Pit)), 4),
            "Pi_K_max": round(float(np.max(PiK)), 4),
            "k_peak_extract": int(ks[np.argmax(-Tbu)]),
            "k_peak_ind": int(ks[np.argmax(Tind)]),
            "frac_extract_k_le_4": round(float(np.sum(np.maximum(0, -Tbu[:4])) / max(np.sum(np.maximum(0, -Tbu)), 1e-30)), 4),
            "frac_extract_k_le_6": round(float(np.sum(np.maximum(0, -Tbu[:6])) / max(np.sum(np.maximum(0, -Tbu)), 1e-30)), 4),
        }

    return {
        "run": name, "N": N, "kdeal": kdeal, "nu": nu, "eta": eta, "Pm": round(Pm, 3),
        "dt": dt, "t_mhd_end": round(float(t_rel[-1]), 2),
        "k_nu": round(k_nu, 2), "k_eta": round(k_eta, 2),
        "kmax_over_keta": round(kdeal / k_eta, 3),
        "Re_hyd": round(float(df["Re"].iloc[0]), 1), "Rm_hyd": round(float(df["Rm"].iloc[0]), 1),
        "Re_late": round(Re_late, 1), "Rm_late": round(Rm_late, 1),
        "EK_hyd": round(float(EK[0]), 4), "EK_late": round(EK_late, 4),
        "EM_max": round(EM_max, 4), "EM_late": round(EM_late, 4),
        "chi_max": round(chi_max, 4), "chi_late": round(chi_late, 4),
        "kM_kV_late": round(kM_kV_late, 3), "epsM_frac_late": round(epsM_frac_late, 4),
        "gamma_kin": round(gamma_kin, 4) if np.isfinite(gamma_kin) else None,
        "zeta_lin": round(zeta_lin, 5) if np.isfinite(zeta_lin) else None,
        "zeta_r2": round(r2_lin, 4) if np.isfinite(r2_lin) else None,
        "zeta_mean_nl": round(zeta_mean_nl, 5) if np.isfinite(zeta_mean_nl) else None,
        "zeta_peak": round(zeta_peak, 5) if np.isfinite(zeta_peak) else None,
        "EM_t10": round(em_t10, 4) if np.isfinite(em_t10) else None,
        "EM_t14": round(em_t14, 4) if np.isfinite(em_t14) else None,
        "chi_t14": round(chi_t14, 4) if np.isfinite(chi_t14) else None,
        "max_H_K_rel": round(float(df["H_K_rel"].max()), 5),
        "max_cfl": round(float(df["cfl"].max()), 3),
        "wall_s": spec.get("wall_s"),
        "geom_kin": g_kin, "geom_nl": g_nl, "geom_late": g_late,
        "flux_mid": flux_info,
    }


def main():
    ts_files = sorted(glob.glob(os.path.join(TMP_DIR, "dns_*_ts.csv")))
    dns_runs = []
    for fpath in ts_files:
        base = os.path.basename(fpath).replace("_ts.csv", "")
        spath = os.path.join(TMP_DIR, f"{base}_spectra.json")
        rec = analyze_dns_run(base, fpath, spath)
        dns_runs.append(rec)
        print(
            f"{base:18s} N={rec['N']:3d} Pm={rec['Pm']:4.1f} Re={rec['Re_late']:5.1f} Rm={rec['Rm_late']:5.1f} "
            f"zeta_lin={str(rec['zeta_lin']):>8s} chi_late={rec['chi_late']:.4f} "
            f"fold_nl={rec['geom_nl'].get('fold_ratio')} kurt_nl={rec['geom_nl'].get('kurt_B')} "
            f"kstr/kM={rec['geom_nl'].get('k_str_over_k_M')}"
        )

    # Save compact CSV summary
    csv_cols = [
        "run", "N", "Pm", "nu", "eta", "dt", "kmax_over_keta",
        "Re_hyd", "Rm_hyd", "Re_late", "Rm_late", "EK_hyd", "EK_late",
        "EM_late", "chi_late", "kM_kV_late", "epsM_frac_late",
        "gamma_kin", "zeta_lin", "zeta_r2", "zeta_mean_nl", "zeta_peak",
        "EM_t10", "EM_t14", "chi_t14", "max_H_K_rel", "max_cfl", "wall_s",
    ]
    with open(os.path.join(SUB_DIR, "dns_summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=csv_cols + ["fold_nl", "kurt_nl", "k_par_nl", "k_BxJ_nl", "k_stretch_nl", "k_M_nl", "slope_kB_nl"])
        w.writeheader()
        for r in dns_runs:
            row = {c: r.get(c, "") for c in csv_cols}
            gn = r.get("geom_nl", {})
            row.update({
                "fold_nl": gn.get("fold_ratio", ""),
                "kurt_nl": gn.get("kurt_B", ""),
                "k_par_nl": gn.get("k_par", ""),
                "k_BxJ_nl": gn.get("k_BxJ", ""),
                "k_stretch_nl": gn.get("k_stretch", ""),
                "k_M_nl": gn.get("k_M", ""),
                "slope_kB_nl": gn.get("slope_kB", ""),
            })
            w.writerow(row)

    # Direct matched-parameter DNS vs EDQNM confrontation table (full nonlinear+saturation runs)
    ed_path = os.path.join(SUB_DIR, "edqnm_dns_matched.json")
    ed_matched = json.load(open(ed_path))["runs"] if os.path.exists(ed_path) else []
    confrontation = []
    for dr in dns_runs:
        if dr["t_mhd_end"] < 10.0:
            continue
        # Match by (nu, eta) against EDQNM kmin=1.0 (periodic box k_min=1) and kmin=0.25
        m10 = [e for e in ed_matched if abs(e["nu"] - dr["nu"]) < 1e-9 and abs(e["eta"] - dr["eta"]) < 1e-9 and abs(e["kmin"] - 1.0) < 1e-6]
        m025 = [e for e in ed_matched if abs(e["nu"] - dr["nu"]) < 1e-9 and abs(e["eta"] - dr["eta"]) < 1e-9 and abs(e["kmin"] - 0.25) < 1e-6]
        if m10:
            e10 = m10[0]
            e025 = m025[0] if m025 else {}
            z_dns = dr["zeta_lin"]
            z_ed10 = e10["zeta_lin"]
            z_ed025 = e025.get("zeta_lin")
            confrontation.append({
                "dns_run": dr["run"], "N": dr["N"], "Pm": dr["Pm"], "nu": dr["nu"], "eta": dr["eta"],
                "Re_dns": dr["Re_late"], "Rm_dns": dr["Rm_late"],
                "zeta_dns": z_dns, "zeta_edqnm_kmin1": z_ed10, "zeta_edqnm_kmin025": z_ed025,
                "zeta_ratio_dns_over_edqnm1": round(z_dns / z_ed10, 4) if (z_dns and z_ed10) else None,
                "chi_dns": dr["chi_late"], "chi_edqnm_kmin1": e10["chi_sat"],
                "kstr_over_kM_dns": dr["geom_nl"].get("k_str_over_k_M"),
                "kstr_over_kM_edqnm1": round(e10["k_stretch_mid"] / e10["k_M_mid"], 4) if e10.get("k_M_mid") else None,
                "kpar_over_kstr_dns": dr["geom_nl"].get("k_par_over_k_str"),
                "fold_ratio_nl_dns": dr["geom_nl"].get("fold_ratio"),
                "fold_ratio_late_dns": dr["geom_late"].get("fold_ratio"),
                "fold_excess_over_sqrt2": round(dr["geom_nl"]["fold_ratio"] / np.sqrt(2.0), 4) if dr["geom_nl"].get("fold_ratio") else None,
                "kurt_B_nl_dns": dr["geom_nl"].get("kurt_B"),
                "frac_extract_k_le_4": dr["flux_mid"].get("frac_extract_k_le_4"),
            })

    # Matched-time early-growth spatial & temporal grid convergence at Pm=4 (t = 3.0, 4.0, 4.5, 5.0)
    pm4_early = []
    for run_name in ["dns_64_pm4", "dns_64_pm4_dt2", "dns_96_pm4", "dns_128_pm4"]:
        fpath = os.path.join(TMP_DIR, f"{run_name}_ts.csv")
        if not os.path.exists(fpath):
            continue
        df_r = pd.read_csv(fpath)
        meta_r = [r for r in dns_runs if r["run"] == run_name][0]
        rec_e = {
            "run": run_name, "N": meta_r["N"], "dt": meta_r["dt"],
            "kmax_over_keta": meta_r["kmax_over_keta"], "snapshots": {},
        }
        for t_target in [3.0, 4.0, 4.5, 5.0]:
            idx = int(np.argmin(np.abs(df_r["t"].to_numpy() - t_target)))
            row = df_r.iloc[idx]
            if abs(float(row["t"]) - t_target) < 0.05:
                snap = {
                    "t": round(float(row["t"]), 4),
                    "EK": round(float(row["EK"]), 4),
                    "EM": round(float(row["EM"]), 6),
                    "k_M": round(float(row["k_M"]), 3),
                    "k_rms_b": round(float(row["k_rms_b"]), 3),
                    "k_stretch": round(float(row["k_stretch"]), 3),
                    "k_eq": round(float(row["k_eq"]), 2) if np.isfinite(row["k_eq"]) else None,
                }
                if np.isfinite(row["fold_ratio"]):
                    snap.update({
                        "k_par": round(float(row["k_par"]), 3),
                        "k_BxJ": round(float(row["k_BxJ"]), 3),
                        "k_BdJ": round(float(row["k_BdJ"]), 3),
                        "fold_ratio": round(float(row["fold_ratio"]), 4),
                        "rho_kB": round(float(row["rho_kB"]), 4),
                        "slope_kB": round(float(row["slope_kB"]), 4),
                        "kurt_B": round(float(row["kurt_B"]), 3),
                    })
                rec_e["snapshots"][f"t={t_target:.1f}"] = snap
        pm4_early.append(rec_e)

    out = {
        "dns_runs": dns_runs,
        "dns_vs_edqnm_confrontation": confrontation,
        "pm4_early_grid_convergence": pm4_early,
    }
    with open(os.path.join(SUB_DIR, "dns_edqnm_comparison.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {SUB_DIR}/dns_summary.csv and {SUB_DIR}/dns_edqnm_comparison.json")


if __name__ == "__main__":
    main()
