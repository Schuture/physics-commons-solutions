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
_ENV_TMP = os.environ.get("DNS_TMP_DIR", ".tmp/PC-004597")
_BUNDLED_DNS = os.path.join(SUB_DIR, "dns_data")
TMP_DIR = _ENV_TMP if glob.glob(os.path.join(_ENV_TMP, "dns_*_ts.csv")) else _BUNDLED_DNS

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

    # Nonlinear growth phase on common windows matched identically to EDQNM:
    #   Primary:   EM in [0.10, 0.70] * EM_max (rising segment up to i_peak)
    #   Secondary: EM in [0.08, 0.55] * EM_max (matching original EDQNM window)
    # Plus EM_late-referenced variants for robustness against saturation fluctuations.
    i_peak = int(np.argmax(EM))
    rising = np.arange(len(EM)) <= i_peak

    def _dns_window_stats(lo_frac, hi_frac, EM_ref):
        mask = (EM >= lo_frac * EM_ref) & (EM <= hi_frac * EM_ref) & rising
        if np.sum(mask) < 4:
            return {}
        coef = np.polyfit(t_rel[mask], EM[mask], 1)
        y_hat = np.polyval(coef, t_rel[mask])
        r2 = float(1.0 - np.sum((EM[mask] - y_hat) ** 2) / (np.sum((EM[mask] - np.mean(EM[mask])) ** 2) + 1e-30))
        sub_all = df[mask]
        sub_g = sub_all.dropna(subset=["fold_ratio"])
        out_w = {
            "n_all": int(len(sub_all)),
            "n_geom": int(len(sub_g)),
            "t_rel_start": round(float(t_rel[mask][0]), 2),
            "t_rel_end": round(float(t_rel[mask][-1]), 2),
            "zeta_lin": round(float(coef[0]), 5),
            "zeta_r2": round(r2, 4),
            "zeta_mean_nl": round(float(np.mean(zeta[mask])), 5),
            "k_stretch_all": round(float(sub_all["k_stretch"].mean()), 3),
            "k_M_all": round(float(sub_all["k_M"].mean()), 3),
            "k_str_over_k_M_all": round(float((sub_all["k_stretch"] / sub_all["k_M"]).mean()), 4),
        }
        if len(sub_g) > 0:
            out_w.update({
                "k_stretch_geom": round(float(sub_g["k_stretch"].mean()), 3),
                "k_M_geom": round(float(sub_g["k_M"].mean()), 3),
                "k_str_over_k_M_geom": round(float((sub_g["k_stretch"] / sub_g["k_M"]).mean()), 4),
                "k_par_over_k_str": round(float((sub_g["k_par"] / sub_g["k_stretch"]).mean()), 4),
                "fold_ratio": round(float(sub_g["fold_ratio"].mean()), 4),
                "kurt_B": round(float(sub_g["kurt_B"].mean()), 3),
            })
        return out_w

    nl_lo = max(0.02, 0.10 * EM_max)
    nl_hi = min(0.75 * EM_max, max(nl_lo * 2.5, 0.70 * EM_max))
    nl = (EM >= nl_lo) & (EM <= nl_hi) & rising
    if np.sum(nl) >= 4:
        coef = np.polyfit(t_rel[nl], EM[nl], 1)
        zeta_lin = float(coef[0])
        y_hat = np.polyval(coef, t_rel[nl])
        r2_lin = float(1.0 - np.sum((EM[nl] - y_hat) ** 2) / (np.sum((EM[nl] - np.mean(EM[nl])) ** 2) + 1e-30))
        zeta_mean_nl = float(np.mean(zeta[nl]))
        zeta_peak = float(np.max(zeta[:i_peak + 1]))
    else:
        zeta_lin = r2_lin = zeta_mean_nl = zeta_peak = np.nan

    win_10_70 = _dns_window_stats(0.10, 0.70, EM_max)
    win_08_55 = _dns_window_stats(0.08, 0.55, EM_max)
    win_10_70_late = _dns_window_stats(0.10, 0.70, EM_late)
    win_08_55_late = _dns_window_stats(0.08, 0.55, EM_late)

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
        "window_10_70": win_10_70,
        "window_08_55": win_08_55,
        "window_10_70_emlate": win_10_70_late,
        "window_08_55_emlate": win_08_55_late,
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
        w = csv.DictWriter(
            f,
            fieldnames=csv_cols + [
                "zeta_lin_08_55", "zeta_r2_08_55", "kstr_kM_10_70_all", "kstr_kM_08_55_all",
                "fold_nl", "kurt_nl", "k_par_nl", "k_BxJ_nl", "k_stretch_nl", "k_M_nl", "slope_kB_nl",
            ],
        )
        w.writeheader()
        for r in dns_runs:
            row = {c: r.get(c, "") for c in csv_cols}
            gn = r.get("geom_nl", {})
            w10 = r.get("window_10_70", {})
            w08 = r.get("window_08_55", {})
            row.update({
                "zeta_lin_08_55": w08.get("zeta_lin", ""),
                "zeta_r2_08_55": w08.get("zeta_r2", ""),
                "kstr_kM_10_70_all": w10.get("k_str_over_k_M_all", ""),
                "kstr_kM_08_55_all": w08.get("k_str_over_k_M_all", ""),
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
    ed_blob = json.load(open(ed_path)) if os.path.exists(ed_path) else {}
    ed_matched = ed_blob.get("runs", [])
    ed_sens = ed_blob.get("sensitivity_audit", [])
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
            w10_d = dr.get("window_10_70", {})
            w08_d = dr.get("window_08_55", {})
            w10_e = e10.get("window_10_70", {})
            w08_e = e10.get("window_08_55", {})
            w10_e025 = e025.get("window_10_70", {})
            w08_e025 = e025.get("window_08_55", {})
            kd_key = "k_str_over_k_M_int_kd32" if dr["kdeal"] >= 32 else "k_str_over_k_M_int_kd21"

            z_d10 = w10_d.get("zeta_lin")
            z_e10 = w10_e.get("zeta_lin")
            z_d08 = w08_d.get("zeta_lin")
            z_e08 = w08_e.get("zeta_lin")

            ks_d10 = w10_d.get("k_str_over_k_M_all")
            ks_e10 = w10_e.get("k_str_over_k_M_int")
            ks_e10_kd = w10_e.get(kd_key)
            ks_d08 = w08_d.get("k_str_over_k_M_all")
            ks_e08 = w08_e.get("k_str_over_k_M_int")
            ks_e08_kd = w08_e.get(kd_key)

            confrontation.append({
                "dns_run": dr["run"], "N": dr["N"], "kdeal": dr["kdeal"], "Pm": dr["Pm"],
                "nu": dr["nu"], "eta": dr["eta"],
                "Re_dns": dr["Re_late"], "Rm_dns": dr["Rm_late"],
                "Re_edqnm_kmin1": e10["Re_sat"], "Rm_edqnm_kmin1": e10["Rm_sat"],
                # Common window [0.10, 0.70] * EM_max (EM_sat in EDQNM)
                "fit_window_primary": "[0.10, 0.70] * EM_max",
                "zeta_dns_10_70": z_d10,
                "zeta_edqnm_kmin1_10_70": z_e10,
                "zeta_edqnm_kmin025_10_70": w10_e025.get("zeta_lin"),
                "zeta_ratio_10_70": round(z_d10 / z_e10, 4) if (z_d10 and z_e10) else None,
                # Common window [0.08, 0.55] * EM_max (EM_sat in EDQNM)
                "fit_window_secondary": "[0.08, 0.55] * EM_max",
                "zeta_dns_08_55": z_d08,
                "zeta_edqnm_kmin1_08_55": z_e08,
                "zeta_edqnm_kmin025_08_55": w08_e025.get("zeta_lin"),
                "zeta_ratio_08_55": round(z_d08 / z_e08, 4) if (z_d08 and z_e08) else None,
                # Saturated energy ratio
                "chi_dns": dr["chi_late"], "chi_edqnm_kmin1": e10["chi_sat"],
                # Apples-to-apples net integer-shell phase-averaged k_stretch / k_M on [0.10, 0.70]
                "kstr_over_kM_dns_10_70": ks_d10,
                "kstr_over_kM_dns_10_70_geom": w10_d.get("k_str_over_k_M_geom"),
                "kstr_over_kM_edqnm1_int_10_70": ks_e10,
                "kstr_over_kM_edqnm1_int_kdeal_10_70": ks_e10_kd,
                "kstr_over_kM_edqnm1_nat_10_70": w10_e.get("k_str_over_k_M_nat"),
                "kstr_over_kM_diff_pct_10_70": round(100.0 * (ks_d10 - ks_e10) / ks_e10, 2) if (ks_d10 and ks_e10) else None,
                "kstr_over_kM_diff_pct_kdeal_10_70": round(100.0 * (ks_d10 - ks_e10_kd) / ks_e10_kd, 2) if (ks_d10 and ks_e10_kd) else None,
                # Apples-to-apples net integer-shell phase-averaged k_stretch / k_M on [0.08, 0.55]
                "kstr_over_kM_dns_08_55": ks_d08,
                "kstr_over_kM_edqnm1_int_08_55": ks_e08,
                "kstr_over_kM_edqnm1_int_kdeal_08_55": ks_e08_kd,
                "kstr_over_kM_diff_pct_08_55": round(100.0 * (ks_d08 - ks_e08) / ks_e08, 2) if (ks_d08 and ks_e08) else None,
                "kstr_over_kM_diff_pct_kdeal_08_55": round(100.0 * (ks_d08 - ks_e08_kd) / ks_e08_kd, 2) if (ks_d08 and ks_e08_kd) else None,
                # Folded-field geometry & large-scale extraction
                "kpar_over_kstr_dns": dr["geom_nl"].get("k_par_over_k_str"),
                "fold_ratio_nl_dns": dr["geom_nl"].get("fold_ratio"),
                "fold_ratio_late_dns": dr["geom_late"].get("fold_ratio"),
                "fold_excess_over_sqrt2": round(dr["geom_nl"]["fold_ratio"] / np.sqrt(2.0), 4) if dr["geom_nl"].get("fold_ratio") else None,
                "kurt_B_nl_dns": dr["geom_nl"].get("kurt_B"),
                "frac_extract_k_le_4_dns_mid": dr["flux_mid"].get("frac_extract_k_le_4"),
                "frac_extract_k_le_4_edqnm1_chi015": e10.get("frac_extract_k_le_4_chi015"),
                "frac_extract_k_le_4_edqnm1_10_70": w10_e.get("frac_extract_k_le_4"),
                "frac_extract_k_le_4_edqnm1_08_55": w08_e.get("frac_extract_k_le_4"),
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

    # Matched-parameter sensitivity comparison (shell forcing, species-split damping, Cs in {0.20, 0.36})
    sens_comp = []
    for srow in ed_sens:
        matched_dns = [r for r in dns_runs if r["t_mhd_end"] >= 10.0 and abs(r["nu"] - srow["nu"]) < 1e-9 and abs(r["eta"] - srow["eta"]) < 1e-9]
        for dr in matched_dns:
            if dr["run"] == "dns_64_pm4_dt2":
                continue
            w10_d = dr.get("window_10_70", {})
            w08_d = dr.get("window_08_55", {})
            zd10, ze10 = w10_d.get("zeta_lin"), srow.get("zeta_10_70")
            zd08, ze08 = w08_d.get("zeta_lin"), srow.get("zeta_08_55")
            kd10, ke10 = w10_d.get("k_str_over_k_M_all"), srow.get("kstr_over_kM_int_10_70")
            kd08, ke08 = w08_d.get("k_str_over_k_M_all"), srow.get("kstr_over_kM_int_08_55")
            sens_comp.append({
                "variant": srow["variant"], "dns_run": dr["run"], "N": dr["N"], "Pm": dr["Pm"],
                "zeta_ratio_10_70": round(zd10 / ze10, 4) if (zd10 and ze10) else None,
                "zeta_ratio_08_55": round(zd08 / ze08, 4) if (zd08 and ze08) else None,
                "kstr_over_kM_ed_10_70": ke10,
                "kstr_over_kM_diff_pct_10_70": round(100.0 * (kd10 - ke10) / ke10, 2) if (kd10 and ke10) else None,
                "kstr_over_kM_ed_08_55": ke08,
                "kstr_over_kM_diff_pct_08_55": round(100.0 * (kd08 - ke08) / ke08, 2) if (kd08 and ke08) else None,
                "frac_extract_k_le_4_ed_10_70": srow.get("frac_extract_k_le_4_10_70"),
            })

    out = {
        "dns_runs": dns_runs,
        "dns_vs_edqnm_confrontation": confrontation,
        "edqnm_sensitivity_comparison": sens_comp,
        "pm4_early_grid_convergence": pm4_early,
    }
    with open(os.path.join(SUB_DIR, "dns_edqnm_comparison.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved {SUB_DIR}/dns_summary.csv and {SUB_DIR}/dns_edqnm_comparison.json")


if __name__ == "__main__":
    main()
