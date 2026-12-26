#!/usr/bin/env python3
"""Absolute-frequency checks for PC-003234.

The survey in analyze_roskilde.py is unchanged by this sensitivity analysis.
Truncate *before* peak finding. Only full-window spectra can enter the temperature
comparison. Short fits in dc704_cutoff.csv measure sensitivity only. Use the mean
shape parameter of the full-window DC704 subset for an extrapolation diagnostic.
"""
import argparse
import csv
from collections import Counter, defaultdict
from dataclasses import replace
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize_scalar

import analyze_roskilde as ar
import load_roskilde as lr
from theory_analysis import gg_chi_pp


ROOT = Path(__file__).resolve().parent
RES = ROOT / "results"
CAP = 100_000.0  # Hz, inclusive
WINDOW = (-0.8, 1.5)
GRID = np.linspace(*WINDOW, 47)


def clip_record(record, cap):
    keep = record.freq_Hz <= cap
    return replace(record, freq_Hz=record.freq_Hz[keep], loss=record.loss[keep],
                   real=None if record.real is None else record.real[keep])


def selected(meta):
    return ar.window_mask(meta["_dl"], meta["_lyn"], meta["_i_left_min"], WINDOW)


def fixed_log_loss(log_w):
    return np.log10(gg_chi_pp(10.0 ** np.atleast_1d(log_w), 2.0, 0.5))


def scaled_rmse(meta, peak):
    """Compare directly at measured frequencies, with no fitted offsets."""
    use = selected(meta)
    predicted = fixed_log_loss(meta["_dl"][use] + peak.x) + peak.fun
    return float(np.sqrt(np.mean((meta["_lyn"][use] - predicted)**2)))


def qc(meta, status):
    if status != "ok":
        return status
    reason = ar.peak_coverage_reason(meta)
    if reason != "ok":
        return reason
    x = meta["_dl"][selected(meta)]
    if len(x) < 10 or np.ptp(x) < 1.2:
        return "fit_window_too_sparse"
    return "ok"


def band_status(meta, status):
    """Require usual QC and that the usable scan brackets the whole window."""
    reason = qc(meta, status)
    if reason != "ok":
        return reason
    if meta["_dl"][meta["_i_left_min"]] > WINDOW[0]:
        return "low_end_truncated"
    if meta["hi_dec"] < WINDOW[1]:
        return "high_end_truncated"
    return "ok"


def gg_fits(lib, meta):
    mask = selected(meta)
    x = meta["_dl"][mask]
    y = meta["_lyn"][mask]
    free = ar.fit_gg_free(lib, x, y)
    fixed = ar.fit_fixed(lib, x, y, lib.gg_050)
    return {
        "n": len(x),
        "span_dec": round(float(np.ptp(x)), 6),
        "x_hi": round(float(x[-1]), 6),
        "beta_GG2_free": round(free["beta"], 6),
        "rmse_GG2_free": round(free["rmse"], 7),
        "rmse_GG2_0.5": fixed["rmse"],
    }


def diagnostic(lib, meta, status):
    # Relax coverage and total-span checks ONLY for sensitivity to the cut.
    # Retain an interior peak, both sides of that peak and >=10 points.
    if status != "ok":
        return {}
    x = meta["_dl"][selected(meta)]
    if len(x) < 10 or not (x[0] < 0 < x[-1]):
        return {}
    return gg_fits(lib, meta)


def write_table(name, rows):
    with (RES / name).open("w", newline="") as f:
        writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def summarize(rows, curves):
    rows = sorted(rows, key=lambda r: r["temp_K"])
    b = np.array([r["beta_GG2_free"] for r in rows])
    e = np.array([r["rmse_GG2_0.5"] for r in rows])
    summary = {
        "n": len(rows),
        "T_range_K": [rows[0]["temp_K"], rows[-1]["temp_K"]],
        "log10_fmax_range": [min(r["log10_fmax"] for r in rows),
                             max(r["log10_fmax"] for r in rows)],
        "mean_beta": round(float(b.mean()), 7),
        "sample_sd_beta": round(float(b.std(ddof=1)), 7) if len(b) > 1 else None,
        "beta_range": [float(b.min()), float(b.max())],
        "beta_cold_to_hot": [float(b[0]), float(b[-1])],
        "median_beta": round(float(np.median(b)), 7),
        "fixed_rmse_range": [float(e.min()), float(e.max())],
        "median_fixed_rmse": float(np.median(e)),
        "n_fixed_rmse_le_025": int(np.sum(e <= 0.025)),
    }
    if curves is not None and len(rows) > 1:
        # RMS across the 47 scaled frequencies of the between-spectrum sample
        # standard deviation. No fitted shifts in this shape-collapse check.
        summary["tts_rms_log10"] = round(float(np.sqrt(np.mean(np.var(curves, axis=0, ddof=1)))), 7)
    if curves is not None:
        scaled = [r["rmse_GG2_0.5_no_offsets"] for r in rows]
        slopes = [r["beta_min_1.5"] for r in rows if r["beta_min_1.5"] is not None]
        clean = [r["rmse_GG2_0.5"] for r in rows if not r["n_other_maxima_in_flank"]]
        summary.update({
            "median_rmse_no_offsets": float(np.median(scaled)),
            "rmse_range_no_offsets": [min(scaled), max(scaled)],
            "n_with_beta_min_1.5": len(slopes),
            "median_beta_min_1.5": float(np.median(slopes)) if slopes else None,
            "n_without_other_flank_maxima": len(clean),
            "median_fixed_rmse_without_other_flank_maxima": float(np.median(clean)) if clean else None,
        })
    return summary


def dc704_row(lib, rec, meta, reason, cut, cut_status):
    main = gg_fits(lib, meta) if reason == "ok" else {}
    capped = diagnostic(lib, cut, cut_status) if reason == "ok" else {}
    row = {
        "dataset": rec.dataset,
        "temp_K": round(rec.temp_K, 6),
        "log10_fmax": round(float(meta["log10_fmax"]), 6) if meta else None,
        "nominal_QC": reason,
        "unclipped_lo_dec": round(float(meta["lo_dec"]), 6) if meta else None,
        "unclipped_hi_dec": round(float(meta["hi_dec"]), 6) if meta else None,
        "nominal_n": main.get("n"),
        "nominal_beta": main.get("beta_GG2_free"),
        "nominal_free_rmse": main.get("rmse_GG2_free"),
        "cut_QC": qc(cut, cut_status),
        "cut_full_window": int(reason == "ok" and band_status(cut, cut_status) == "ok"),
        "cut_measurement_n": int(np.sum(rec.freq_Hz <= CAP)),
        "cut_max_measured_Hz": float(np.max(rec.freq_Hz[rec.freq_Hz <= CAP])),
        "cut_log10_fmax": round(float(cut["log10_fmax"]), 6) if cut is not None else None,
        "cut_hi_dec": round(float(cut["hi_dec"]), 6) if cut else None,
        "cut_n": capped.get("n"),
        "cut_span_dec": capped.get("span_dec"),
        "cut_x_hi": capped.get("x_hi"),
        "cut_beta": capped.get("beta_GG2_free"),
        "cut_free_rmse": capped.get("rmse_GG2_free"),
        "cut_fixed_rmse": capped.get("rmse_GG2_0.5"),
    }
    # Neighboring absolute caps test sensitivity to the last retained point.
    for cap in (80_000, 120_000):
        m, s = ar.extract_peak_and_metrics(clip_record(rec, cap))
        fit = diagnostic(lib, m, s) if reason == "ok" else {}
        row[f"beta_at_{cap}_Hz"] = fit.get("beta_GG2_free")
    return row


def held_out(lib, record, full_meta, clipped_meta, beta):
    """Compare to a fixed reference, with both shifts fitted below the cap.

    When the peak is outside the truncated scan (239.7 K), use its upper
    boundary as the alignment-window origin. No shape parameter is fitted
    there. The full-scan peak is used solely to report relative positions.
    """
    logf = np.log10(record.freq_Hz)
    logy = np.log10(record.loss)
    if clipped_meta is not None:
        origin = clipped_meta["log10_fmax"]
        level = clipped_meta["log10_ymax"]
        left = clipped_meta["_i_left_min"]
    else:
        origin = np.log10(CAP)
        level = np.max(logy[record.freq_Hz <= CAP])
        left = 0
    x, y = logf - origin, logy - level
    fit_mask = (record.freq_Hz <= CAP) & ar.window_mask(x, y, left, WINDOW)
    template = lib.eval_gg(lib.dl, beta)
    fit = ar.fit_fixed(lib, x[fit_mask], y[fit_mask], template)
    err = y - (fit["amp"] + lib.eval_gg(x - fit["shift"], beta))
    hold = record.freq_Hz > CAP
    rows = [{
        "temp_K": round(record.temp_K, 6),
        "freq_Hz": float(record.freq_Hz[i]),
        "log10_Hz": round(float(logf[i]), 6),
        "x_from_full_peak": round(float(logf[i] - full_meta["log10_fmax"]), 6),
        "held_out": int(hold[i]),
        "log10_obs_minus_model": round(float(err[i]), 8),
    } for i in np.flatnonzero(fit_mask | hold)]

    def first_pair(threshold):
        # Descriptive markers only. These are not noise estimates or change points.
        neg = hold & (err < -threshold)
        hit = np.flatnonzero(neg[:-1] & neg[1:])
        if not hit.size:
            return None
        i = hit[0]
        return {"freq_Hz": float(record.freq_Hz[i]),
                "log10_Hz": round(float(logf[i]), 6),
                "x_from_full_peak": round(float(logf[i] - full_meta["log10_fmax"]), 6)}

    summary = {
        "temp_K": round(record.temp_K, 6),
        "has_cut_peak": clipped_meta is not None,
        "alignment_origin_log10_Hz": round(float(origin), 6),
        "alignment_n": int(fit_mask.sum()),
        "alignment_rmse_log10": round(fit["rmse"], 8),
        "first_pair_below_minus_2_RMSE": first_pair(2 * fit["rmse"]),
        "first_pair_below_minus_0.01": first_pair(0.01),
    }
    return rows, summary


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-dir", type=Path, default=Path(".tmp/PC-003234"))
    args = ap.parse_args()
    lib = ar.ModelLibrary(cache_path=args.data_dir / "model_lib_cache.npz")
    peak = minimize_scalar(lambda logw: -fixed_log_loss(logw)[0], bounds=(-1., 1.),
                           method="bounded", options={"xatol": 1e-12})
    if not peak.success:
        raise RuntimeError("Could not normalize the fixed GG template")
    records = lr.load_all(args.data_dir / "extracted")
    with (RES / "per_spectrum_metrics.csv").open() as f:
        # The non-monoalcohol dielectric keys are unique. Use this file only
        # to cross-check the QC population, never to fit the truncated curves.
        survey = {(r["dataset"], r["liquid"], float(r["temp_K"]), float(r["log10_fmax"])): r
                  for r in csv.DictReader(f) if r["modality"] == "diel"
                  and "monoalcohol" not in r["chem_class"]}

    band_rows, dc_rows, warm = [], [], []
    curves = defaultdict(list)
    statuses = Counter()
    historical = []
    for rec in sorted(records, key=lambda r: (r.liquid, r.temp_K)):
        if rec.modality != "diel" or "monoalcohol" in rec.chem_class:
            continue
        meta, status = ar.extract_peak_and_metrics(rec)
        reason = qc(meta, status)
        dc = rec.liquid == "DC704"
        # Retain the reasons for rejecting DC704 scans, including those
        # near temperatures in Nielsen et al.'s minimum-slope file.
        if reason != "ok" and not dc:
            continue
        trimmed = clip_record(rec, CAP)
        cut, cut_status = ar.extract_peak_and_metrics(trimmed)
        if dc:
            dc_rows.append(dc704_row(lib, rec, meta, reason, cut, cut_status))
            if rec.temp_K >= 233 and meta is not None:
                warm.append((rec, meta, cut))
        if reason != "ok":
            continue
        key = (rec.dataset, rec.liquid, round(rec.temp_K, 3), round(meta["log10_fmax"], 4))
        original = survey.pop(key)
        if dc:
            if abs(float(original["beta_GG2_free"]) - dc_rows[-1]["nominal_beta"]) > 0.000051:
                raise ValueError(f"Nominal DC704 fit differs from survey at {rec.temp_K:g} K")
            if meta["log10_fmax"] <= 3.9:
                historical.append({k: float(original[k]) for k in
                                   ("temp_K", "log10_fmax", "beta_GG2_free", "rmse_GG2_0.5")})
        flag = band_status(cut, cut_status)
        statuses[flag] += 1
        if flag != "ok":
            continue
        fit = gg_fits(lib, cut)
        if np.any(trimmed.freq_Hz[selected(cut)] > CAP):
            raise ValueError("A fit exceeded the cap")
        row = {"dataset": rec.dataset, "liquid": rec.liquid,
               "temp_K": round(rec.temp_K, 6),
               "log10_fmax": round(float(cut["log10_fmax"]), 6),
               "usable_lo_dec": round(float(-cut["_dl"][cut["_i_left_min"]]), 6),
               "usable_hi_dec": round(float(cut["hi_dec"]), 6),
               "max_fitted_Hz": float(trimmed.freq_Hz[selected(cut)][-1]), **fit,
               "beta_min_1.5": cut["beta_min_1.5"],
               "n_other_maxima_in_flank": int(np.sum(cut["_other_hi_maxima_x"] <= WINDOW[1])),
               "rmse_GG2_0.5_no_offsets": scaled_rmse(cut, peak)}
        band_rows.append(row)
        curves[rec.liquid].append(np.interp(GRID, cut["_dl"], cut["_lyn"]))
    if survey:
        raise ValueError(f"Missing original survey rows: {list(survey)}")
    by_liquid = {liq: summarize([r for r in band_rows if r["liquid"] == liq], curves[liq])
                 for liq in sorted(curves)}
    beta_ref = by_liquid["DC704"]["mean_beta"]
    residual_rows, residual_meta = [], []
    for rec, meta, cut in warm:
        rows, info = held_out(lib, rec, meta, cut, beta_ref)
        residual_rows.extend(rows)
        residual_meta.append(info)
    summary = {
        "cap_Hz_inclusive": CAP, "window_dec": WINDOW,
        "nominal_non_mono_diel": sum(statuses.values()),
        "cut_status_counts": dict(statuses),
        "n_full_window_liquids": len(by_liquid),
        "n_full_window_fixed_rmse_le_025": int(sum(
            stats["median_fixed_rmse"] <= 0.025 for stats in by_liquid.values())),
        "full_window_fixed_rmse_le_025": sorted(liq for liq, stats in by_liquid.items()
                                                 if stats["median_fixed_rmse"] <= 0.025),
        "full_window_no_offsets_rmse_le_025": sorted(
            liq for liq, stats in by_liquid.items() if stats["median_rmse_no_offsets"] <= 0.025),
        "full_window_no_other_maxima_rmse_le_025": sorted(
            liq for liq, s in by_liquid.items() if s["n_without_other_flank_maxima"] and
            s["median_fixed_rmse_without_other_flank_maxima"] <= 0.025),
        "full_window_by_liquid": by_liquid,
        "DC704_nominal_scan_status": dict(Counter(r["nominal_QC"] for r in dc_rows)),
        "DC704_legacy_uncut_log10_fmax_le_3.9": summarize(historical, None),
        "DC704_held_out_reference_beta": beta_ref,
        "DC704_held_out": residual_meta,
    }
    write_table("band_limited_dielectric.csv", band_rows)
    write_table("dc704_cutoff.csv", dc_rows)
    write_table("dc704_residuals.csv", residual_rows)
    (RES / "frequency_audit.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    print("Full-window DC704:", by_liquid["DC704"])
    print("DC704 residual markers:", residual_meta)


if __name__ == "__main__":
    main()
