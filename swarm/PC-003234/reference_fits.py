#!/usr/bin/env python3
"""Independent numerical check of the DC704 fits and the borderline APAED median.

Read the source matrices directly. This script does not import the analysis,
loader, theory code or interpolation cache. It refits continuous GG(2,beta)
curves by quadrature with a profiled log amplitude. It also shortens the
reference scans to the reduced-frequency limits of the warm diagnostics.
Run after frequency_audit.py with the same --data-dir.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, minimize_scalar

RES = Path(__file__).resolve().parent / "results"
CAP_HZ = 100_000.0
BETA_LIMITS = (0.2, 1.3)


def raw_scans(extracted):
    """The 2005 archive uses negative imaginary parts and a common f vector."""
    old = extracted / "J_Chem_Phys_123_234511_data" / "DC704"
    f = np.loadtxt(old / "dielFr.dat")
    imag = np.loadtxt(old / "dielIm.dat")
    temps = np.loadtxt(old / "dielTemp.dat")
    for t, loss in zip(temps, -imag.T, strict=True):
        yield "DC704", "JCP123_2005", t, f, loss
    new = extracted / "J_Chem_Phys_130_154508_data"
    for liquid, folder in (
        ("DC704", "Tetraphenyltetramethyltrisiloxane"),
        ("APAED", "2phenyl5acetomethyl5ethyl1_3dioxocyclohexane"),
    ):
        freq, imag, temps = [np.loadtxt(new / folder / f"{liquid}_{tag}.dat")
                             for tag in ("Freq", "Imag", "Temp")]
        for t, f, loss in zip(temps, freq.T, imag.T, strict=True):
            yield liquid, "JCP130_2009", t, f, loss


def measured_window(freq, loss, max_hz):
    """Locate the interior peak in these particular source matrices.

    Use a local polynomial in log axes. None of the fitted windows in this
    check needs additional exclusions for a conductivity upturn or y < -2.5.
    """
    valid = (freq > 0) & (freq <= max_hz) & (loss > 0) & np.isfinite(loss)
    f, y = np.log10(freq[valid]), np.log10(loss[valid])
    order = np.argsort(f)
    f, y = f[order], y[order]
    if len(f) < 12 or np.any(np.diff(f) <= 0):
        raise ValueError("Unexpected frequency grid")
    maxima = np.flatnonzero(y[2:-2] == np.max(np.lib.stride_tricks.sliding_window_view(y, 5), axis=1)) + 2
    peaks = [j for j in maxima if y[j] - max(y[j-1], y[j+1]) < 0.25]
    if not peaks:
        return None
    i = max(peaks, key=y.__getitem__)
    near = np.flatnonzero((abs(f - f[i]) <= 0.45) & (y >= y[i] - 0.12))
    if len(near) < 5:
        near = np.arange(max(0, i-3), min(len(f), i+4))
    poly = np.polynomial.Polynomial.fit(f[near], y[near], 2)
    vertex = poly.deriv().roots()[0]
    if abs(vertex - f[i]) <= 0.35 and poly.deriv(2)(vertex) < -2.e-4:
        center, height = vertex, poly(vertex)
    else:
        center, height = f[i], y[i]
    x = f - center
    fit = (x >= -0.8) & (x <= 1.5)
    return float(center), x[fit], y[fit] - height


def refit(x, y, step, fixed=False):
    """Integrate over u=ln(tau/tau0). Absorb the normalizing prefactor in a.

    log10(w*tau0) = x + offset. Eliminate the vertical shift by subtracting
    the mean log residual. Check the equivalent peak-normalized offsets at
    the optimum against the survey bounds.
    """
    u = np.linspace(-32., 4., round(36 / step) + 1)
    tau = np.exp(u)
    density_log = u - 0.5*tau**2
    weights = np.full(len(u), step)
    weights[[0, -1]] *= 0.5

    def curve(logw, beta):
        wt = 10.**np.atleast_1d(logw)[:, None] * tau
        return np.log10((wt / (1. + wt**2)) @ (weights * np.exp(beta*density_log)))

    def residual(p):
        r = curve(x + p[0], 0.5 if fixed else p[1]) - y
        return r - r.mean()

    p0 = [0.2] if fixed else [0.2, 0.5]
    bounds = ([-1.5], [1.5]) if fixed else ([-1.5, BETA_LIMITS[0]], [1.5, BETA_LIMITS[1]])
    fit = least_squares(residual, p0, bounds=bounds, ftol=1e-12, xtol=1e-12, gtol=1e-12)
    if not fit.success:
        raise RuntimeError(fit.message)
    b = 0.5 if fixed else float(fit.x[1])
    peak = minimize_scalar(lambda logw: -curve(logw, b)[0], bounds=(-1.5, 1.5), method="bounded")
    shift = peak.x - fit.x[0]
    amplitude = np.mean(y - curve(x + fit.x[0], b)) - peak.fun
    if not peak.success or max(abs(shift), abs(amplitude)) >= 0.5:
        raise ValueError("An unconstrained offset is incompatible with the survey")
    return b, float(np.sqrt(np.mean(fit.fun**2)))


def read_rows(name):
    with (RES / name).open() as f:
        return list(csv.DictReader(f))


def compare(data_dir):
    dc = {(r["dataset"], float(r["temp_K"])): r for r in read_rows("dc704_cutoff.csv")}
    apaed = {float(r["temp_K"]): r for r in read_rows("per_spectrum_metrics.csv")
             if r["liquid"] == "APAED" and r["modality"] == "diel"}
    full, short, cases, apaed_errors = [], [], [], []
    boundary_peaks = []
    beta_diff, step_diff, fixed_diff = [], [], []
    for liq, source, t, f, loss in raw_scans(data_dir / "extracted"):
        if liq == "APAED":
            if t not in apaed:
                continue
            given = apaed.pop(t)
            center, x, y = measured_window(f, loss, np.inf)
            if abs(center - float(given["log10_fmax"])) > 5.1e-5:
                raise ValueError(f"Peak mismatch at {t:g} K in APAED")
            _, err = refit(x, y, 0.05, fixed=True)
            fixed_diff.append(abs(err - float(given["rmse_GG2_0.5"])))
            apaed_errors.append({"temp_K": float(t), "n": len(x), "fixed_rmse": round(err, 10)})
            continue

        row = dc.pop((source, round(t, 6)))
        if row["nominal_QC"] != "ok":
            if row["cut_QC"] == "no_interior_peak":
                # A direct certificate for the hottest scan. In increasing
                # frequency order all successive positive losses increase.
                use = (f > 0) & (f <= CAP_HZ) & (loss > 0)
                vals = loss[use][np.argsort(f[use])]
                ratios = vals[1:] / vals[:-1]
                if len(vals) < 2 or np.min(ratios) <= 1 or measured_window(f, loss, CAP_HZ) is not None:
                    raise ValueError("Unexpected interior feature in the truncated scan")
                boundary_peaks.append({"dataset": source, "temp_K": round(float(t), 6),
                                       "n_positive": len(vals), "n_increasing": int(sum(ratios > 1)),
                                       "freq_range_Hz": [float(min(f[use])), float(max(f[use]))],
                                       "min_successive_loss_ratio": float(min(ratios))})
            continue
        for kind, cap in (("nominal", np.inf), ("cut", CAP_HZ)):
            center, x, y = measured_window(f, loss, cap)
            key = "log10_fmax" if kind == "nominal" else "cut_log10_fmax"
            if abs(center - float(row[key])) > 5.1e-7 or len(x) != int(row[kind + "_n"]):
                raise ValueError(f"Fit window mismatch for {kind} DC704 at {t:g} K")
            b0, _ = refit(x, y, 0.1)
            beta, error = refit(x, y, 0.05)
            step_diff.append(abs(b0 - beta))
            beta_diff.append(abs(beta - float(row[kind + "_beta"])))
            case = {"dataset": source, "temp_K": round(float(t), 6), "window": kind,
                    "n": len(x), "beta": round(beta, 8), "free_rmse": round(error, 9)}
            if kind == "cut":
                _, err = refit(x, y, 0.05, fixed=True)
                fixed_diff.append(abs(err - float(row["cut_fixed_rmse"])))
                case["fixed_rmse"] = round(err, 10)
                if int(row["cut_full_window"]):
                    full.append((t, x, y, beta))
                else:
                    short.append((t, x[-1], beta))
            cases.append(case)
    if dc or apaed:
        raise ValueError("Some entries were not found in the source files")

    controls = []
    for t, xhi, beta in sorted(short):
        # Keep the peak from each full reference scan. Change only the set of
        # points used in the shape fit, retaining its original sampling grid.
        fits = []
        for ti, x, y, b in sorted(full):
            m = x <= xhi
            if m.sum() < 10 or x[m][-1] <= 0:
                raise ValueError("Insufficient points for matched interval")
            shortened, _ = refit(x[m], y[m], 0.05)
            fits.append({"temp_K": round(float(ti), 6), "n": int(m.sum()),
                         "beta": round(shortened, 8), "delta_beta": round(shortened-b, 8)})
        control_b = [r["beta"] for r in fits]
        deltas = [r["delta_beta"] for r in fits]
        controls.append({"warm_temp_K": round(float(t), 6), "x_limit": round(float(xhi), 6),
                         "warm_beta": round(beta, 8), "control_beta_range": [min(control_b), max(control_b)],
                         "median_delta_beta": round(float(np.median(deltas)), 8),
                         "delta_beta_range": [min(deltas), max(deltas)], "controls": fits})
    summary = {
        "u_range": [-32, 4], "u_steps": [0.1, 0.05], "cap_Hz": CAP_HZ,
        "dc704_window_fits": len(cases), "dc704_full_scans": len(full),
        "dc704_max_abs_beta_difference_on_halving_step": float(max(step_diff)),
        "dc704_max_abs_beta_difference_vs_lookup": float(max(beta_diff)),
        "dc704_full_window_mean_beta": round(float(np.mean([b for _, _, _, b in full])), 8),
        "max_abs_fixed_rmse_difference_vs_lookup": float(max(fixed_diff)),
        "APAED_median_fixed_rmse": float(np.median([r["fixed_rmse"] for r in apaed_errors])),
    }
    return {"summary": summary, "DC704_no_interior_peak_after_cut": boundary_peaks,
            "DC704_short_window_controls": controls,
            "DC704_fits": sorted(cases, key=lambda r: (r["temp_K"], r["window"])),
            "APAED_fixed": apaed_errors}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data-dir", type=Path, default=Path(".tmp/PC-003234"))
    args = ap.parse_args()
    result = compare(args.data_dir)
    (RES / "reference_fits.json").write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print("Continuous GG checks:", result["summary"])


if __name__ == "__main__":
    main()
