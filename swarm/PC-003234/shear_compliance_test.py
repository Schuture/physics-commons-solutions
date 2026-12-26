#!/usr/bin/env python3
"""
Direct experimental test of shear modulus G''(nu) vs retardation compliance J''_ret(nu)
and fluidity Re[1/eta*(nu)] (BOTH raw beta_phi and 1/eta0-subtracted beta_phi_ret!)
on Roskilde shear datasets with resolved low-frequency viscous flow (G''/G' >= 2.5).

Note: phi'(w) = Re[1/eta*(w)] = w*J''_ret(w) + 1/eta0. Subtracting 1/eta0 isolates
the retarded fluidity w*J''_ret(w) ~ w^(1-beta); omitting 1/eta0 biases raw beta_phi
upward by ~+0.03 to +0.12 on [0.8, 2.0] decades above the G'' peak.
Reports BOTH all non-oligomer entries (n=17, incl. 5 GlyWat mixtures) AND pure
molecular liquids only (n=12), with Wilcoxon signed-rank tests.
"""
import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import argparse
import csv
import json
import sys
from collections import defaultdict
from pathlib import Path
import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parent))
import load_roskilde as lr
import analyze_roskilde as ar

OUT_DIR = Path(__file__).resolve().parent / "results"


def extract_jret(rec: lr.SpectrumRecord):
    """Return J''_ret spectrum if G' is present and viscous flow eta_0 is cleanly resolved."""
    if rec.real is None or rec.modality != "shear_G":
        return None
    f = rec.freq_Hz
    gp = rec.real
    gpp = rec.loss
    ok = np.isfinite(f) & (f > 0) & np.isfinite(gp) & np.isfinite(gpp) & (gp > 0) & (gpp > 0)
    if np.sum(ok) < 15:
        return None
    f, gp, gpp = f[ok], gp[ok], gpp[ok]
    w = 2.0 * np.pi * f
    term = np.where((gpp / gp >= 2.5) & (np.arange(len(f)) < len(f) // 3))[0]
    if len(term) < 2:
        return None
    if len(term) >= 3:
        sl = np.polyfit(np.log10(f[term]), np.log10(gpp[term]), 1)[0]
        if not (0.85 <= sl <= 1.15):
            return None
    phi_p = w * gpp / (gp * gp + gpp * gpp)  # Re[1/eta*] = w*J''_ret + 1/eta0
    eta_app = 1.0 / phi_p
    eta0 = float(np.median(eta_app[term[:3]]))
    if not (np.isfinite(eta0) and eta0 > 0):
        return None
    jpp_raw = gpp / (gp * gp + gpp * gpp)
    jpp_ret = jpp_raw - 1.0 / (w * eta0)
    pos = jpp_ret > 0.02 * jpp_raw
    if np.sum(pos) < 12:
        return None
    rec_j = lr.SpectrumRecord(
        dataset=rec.dataset, liquid=rec.liquid, chem_class=rec.chem_class,
        modality="shear_Jret", temp_K=rec.temp_K, pres_MPa=rec.pres_MPa,
        freq_Hz=f[pos], loss=jpp_ret[pos], real=None, source_file=rec.source_file,
    )
    return rec_j, eta0, f, phi_p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", type=Path, default=Path(".tmp/PC-003234"))
    args = ap.parse_args()
    lib = ar.ModelLibrary(cache_path=args.data_dir / "model_lib_cache.npz")
    recs = lr.load_all(args.data_dir / "extracted")

    rows = []
    by_liq = defaultdict(list)
    for r in recs:
        if r.modality != "shear_G":
            continue
        out = extract_jret(r)
        if out is None:
            continue
        rec_j, eta0, f_phi, phi_p = out
        mg, sg = ar.extract_peak_and_metrics(r)
        mj, sj = ar.extract_peak_and_metrics(rec_j)
        if sg != "ok" or sj != "ok":
            continue
        if mj["lo_dec"] < 0.4 or mj["hi_dec"] < 1.2 or mg["lo_dec"] < 0.6 or mg["hi_dec"] < 1.2:
            continue
        fg = ar.fit_models_on_window(lib, mg["_dl"], mg["_lyn"], mg["_i_left_min"], win=(-0.8, 1.5))
        fj = ar.fit_models_on_window(lib, mj["_dl"], mj["_lyn"], mj["_i_left_min"], win=(-0.8, 1.5))
        if fg is None or fj is None:
            continue
        # High-frequency fluidity exponent on dl_G in [0.8, 2.0]:
        #   raw:      beta_phi     = 1 - d log10(phi') / d log10(nu)
        #   retarded: beta_phi_ret = 1 - d log10(phi' - 1/eta0) / d log10(nu)
        dl_phi = np.log10(f_phi) - mg["log10_fmax"]
        mk_p = (dl_phi >= 0.8) & (dl_phi <= 2.0)
        phi_slope = float(np.polyfit(dl_phi[mk_p], np.log10(phi_p[mk_p]), 1)[0]) if np.sum(mk_p) >= 4 else None
        phi_ret = phi_p - 1.0 / eta0
        mk_pr = mk_p & (phi_ret > 0.02 * phi_p)
        phi_ret_slope = float(np.polyfit(dl_phi[mk_pr], np.log10(phi_ret[mk_pr]), 1)[0]) if np.sum(mk_pr) >= 4 else None
        base_frac = float(np.median((1.0 / eta0) / phi_p[mk_p])) if np.sum(mk_p) >= 4 else None

        row = {
            "dataset": r.dataset,
            "liquid": r.liquid,
            "chem_class": r.chem_class,
            "temp_K": round(r.temp_K, 2),
            "G_log10_fmax": round(mg["log10_fmax"], 3),
            "Jret_log10_fmax": round(mj["log10_fmax"], 3),
            "shift_J_minus_G_dec": round(mj["log10_fmax"] - mg["log10_fmax"], 3),
            "G_w_half": round(mg["w_half"], 4) if mg["w_half"] else None,
            "Jret_w_half": round(mj["w_half"], 4) if mj["w_half"] else None,
            "G_beta_GG2": round(fg["models"]["GG2_free"]["beta"], 4),
            "Jret_beta_GG2": round(fj["models"]["GG2_free"]["beta"], 4),
            "G_rmse_GG2_0.5": round(fg["models"]["GG2_0.5"]["rmse"], 5),
            "Jret_rmse_GG2_0.5": round(fj["models"]["GG2_0.5"]["rmse"], 5),
            "G_beta_min_2.0": round(mg["beta_min_2.0"], 4) if mg["beta_min_2.0"] else None,
            "Jret_beta_min_2.0": round(mj["beta_min_2.0"], 4) if mj["beta_min_2.0"] else None,
            "beta_from_fluidity_1_minus_s": round(1.0 - phi_slope, 4) if phi_slope is not None else None,
            "beta_from_fluidity_ret": round(1.0 - phi_ret_slope, 4) if phi_ret_slope is not None else None,
            "viscous_baseline_frac_on_0.8_2.0": round(base_frac, 4) if base_frac is not None else None,
        }
        rows.append(row)
        by_liq[r.liquid].append(row)

    if rows:
        with open(OUT_DIR / "shear_G_vs_Jret.csv", "w", newline="") as f:
            w = csv.DictWriter(f, lineterminator="\n", fieldnames=list(rows[0].keys()))
            w.writeheader()
            w.writerows(rows)
        summary = {}
        for liq, lrs in sorted(by_liq.items()):
            ph_raw = [x["beta_from_fluidity_1_minus_s"] for x in lrs if x["beta_from_fluidity_1_minus_s"] is not None]
            ph_ret = [x["beta_from_fluidity_ret"] for x in lrs if x["beta_from_fluidity_ret"] is not None]
            bf_v = [x["viscous_baseline_frac_on_0.8_2.0"] for x in lrs if x["viscous_baseline_frac_on_0.8_2.0"] is not None]
            n_wh = sum(1 for x in lrs if x["Jret_w_half"] is not None)
            summary[liq] = {
                "chem_class": lrs[0]["chem_class"],
                "n_spec": len(lrs),
                "n_spec_with_Jret_whalf": n_wh,
                "med_shift_J_minus_G_dec": round(float(np.median([x["shift_J_minus_G_dec"] for x in lrs])), 3),
                "med_G_beta_GG2": round(float(np.median([x["G_beta_GG2"] for x in lrs])), 4),
                "med_Jret_beta_GG2": round(float(np.median([x["Jret_beta_GG2"] for x in lrs])), 4),
                "med_G_rmse_GG2_0.5": round(float(np.median([x["G_rmse_GG2_0.5"] for x in lrs])), 5),
                "med_Jret_rmse_GG2_0.5": round(float(np.median([x["Jret_rmse_GG2_0.5"] for x in lrs])), 5),
                "med_beta_fluidity": round(float(np.median(ph_raw)), 4) if ph_raw else None,
                "med_beta_fluidity_ret": round(float(np.median(ph_ret)), 4) if ph_ret else None,
                "med_viscous_baseline_frac": round(float(np.median(bf_v)), 4) if bf_v else None,
            }
            print(f"  {liq:10s} n={len(lrs):2d} (wh={n_wh:2d}) | shift={summary[liq]['med_shift_J_minus_G_dec']:+.3f} | "
                  f"bGG G={summary[liq]['med_G_beta_GG2']:.3f} J={summary[liq]['med_Jret_beta_GG2']:.3f} | "
                  f"rmse G={summary[liq]['med_G_rmse_GG2_0.5']:.4f} J={summary[liq]['med_Jret_rmse_GG2_0.5']:.4f} | "
                  f"b_phi raw={summary[liq]['med_beta_fluidity']} ret={summary[liq]['med_beta_fluidity_ret']} base={summary[liq]['med_viscous_baseline_frac']}")

        # Aggregate stats: all non-oligomer (n=17) vs pure molecular liquids only (n=12)
        agg = {}
        for label, keys in [
            ("non_oligomer_incl_mixtures", [k for k, v in summary.items() if k != "PIB680"]),
            ("pure_molecular_only", [k for k, v in summary.items() if k != "PIB680" and v["chem_class"] != "H_bonded_mixture"]),
        ]:
            g_rm = np.array([summary[k]["med_G_rmse_GG2_0.5"] for k in keys])
            j_rm = np.array([summary[k]["med_Jret_rmse_GG2_0.5"] for k in keys])
            bp_raw = np.array([summary[k]["med_beta_fluidity"] for k in keys if summary[k]["med_beta_fluidity"] is not None])
            bp_ret = np.array([summary[k]["med_beta_fluidity_ret"] for k in keys if summary[k]["med_beta_fluidity_ret"] is not None])
            wres = stats.wilcoxon(g_rm, j_rm)
            agg[label] = {
                "n_liquids": len(keys),
                "liquids": sorted(keys),
                "median_G_rmse_GG2_0.5": round(float(np.median(g_rm)), 5),
                "median_Jret_rmse_GG2_0.5": round(float(np.median(j_rm)), 5),
                "n_Jret_improved": int(np.sum(j_rm < g_rm)),
                "n_Jret_worsened": int(np.sum(j_rm > g_rm)),
                "worsened_liquids": sorted(k for k in keys if summary[k]["med_Jret_rmse_GG2_0.5"] > summary[k]["med_G_rmse_GG2_0.5"]),
                "wilcoxon_G_vs_Jret_p": round(float(wres.pvalue), 4),
                "n_G_compat_025": int(np.sum(g_rm <= 0.025)),
                "n_Jret_compat_025": int(np.sum(j_rm <= 0.025)),
                "median_beta_phi_raw": round(float(np.median(bp_raw)), 4),
                "iqr_beta_phi_raw": round(float(np.subtract(*np.percentile(bp_raw, [75, 25]))), 4),
                "median_beta_phi_ret": round(float(np.median(bp_ret)), 4),
                "iqr_beta_phi_ret": round(float(np.subtract(*np.percentile(bp_ret, [75, 25]))), 4),
                "min_max_beta_phi_ret": [round(float(np.min(bp_ret)), 4), round(float(np.max(bp_ret)), 4)],
            }
            print(f"AGG [{label}] n={len(keys)}: med_rmse G={agg[label]['median_G_rmse_GG2_0.5']:.4f}->J={agg[label]['median_Jret_rmse_GG2_0.5']:.4f} "
                  f"(improved {agg[label]['n_Jret_improved']}/{len(keys)}, worsened={agg[label]['worsened_liquids']}, Wilcoxon p={agg[label]['wilcoxon_G_vs_Jret_p']}) | "
                  f"b_phi raw={agg[label]['median_beta_phi_raw']} (IQR {agg[label]['iqr_beta_phi_raw']}), "
                  f"ret={agg[label]['median_beta_phi_ret']} (IQR {agg[label]['iqr_beta_phi_ret']})")

        out_obj = {"per_liquid": summary, "aggregates": agg}
        with open(OUT_DIR / "shear_G_vs_Jret_summary.json", "w") as f:
            json.dump(out_obj, f, indent=2)
    else:
        print("No spectra passed J_ret terminal-flow QC.")


if __name__ == "__main__":
    main()
