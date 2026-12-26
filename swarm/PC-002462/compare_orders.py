#!/usr/bin/env python3
"""Offline reconstruction of the matched-order and diagnostic tables.

Run linear_scan.py to recompute the signed observer data. The optional
prepare_nr.py rebuilds the SXS subset. No network calls are made here.
"""
from __future__ import annotations

import argparse
import csv
import io
import itertools
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

from linear_scan import CONFIG, FAR, TAU
from qnm_tools import apply_rational_filter, fit_qnms_varpro, kerr_qnm_freq, tail_exponent

HERE = Path(__file__).resolve().parent
ORDERS = (2, 3, 4)
TIMES = (150, 200, 250, 300, 350, 400, 450, 480)
PRIMARY = "3994_Lev3"
MASS_KEYS = ("3991_Lev3", "3997_Lev3", "3998_Lev3")


def read_npz(name):
    with np.load(HERE / name, allow_pickle=False) as data:
        return dict(data)


def rms(z):
    if not np.size(z) or not np.all(np.isfinite(z)):
        raise ValueError("Missing samples in RMS")
    return float(np.sqrt(np.mean(np.abs(z) ** 2)))


def window(u, center, half=2.5):
    """No out-of-range nearest-point substitutions or partial windows."""
    if center - half < u[0] or center + half > u[-1]:
        raise ValueError(f"Window around {center} extends beyond [{u[0]}, {u[-1]}]")
    mask = np.abs(u - center) <= half
    if np.count_nonzero(mask) < 3:
        raise ValueError(f"Insufficient samples around {center}")
    return mask


def intercept_weights(radii, order):
    """Equal-weight least-squares intercept in inverse radius, with scaled columns."""
    radii = np.asarray(radii)
    if order >= len(radii) or np.any(radii <= 0):
        raise ValueError("Invalid fit")
    z = np.median(radii) / radii
    design = np.vander(z, order + 1, increasing=True)
    weights = np.linalg.pinv(design)[0]
    np.testing.assert_allclose(weights @ design, np.eye(order + 1)[0], atol=1e-11)
    return weights


def linear_fits(raw, meta):
    """Fit signed news at common t-r*, then align once per evolution."""
    labels = raw["labels"]
    for key in (PRIMARY, "3994_Lev2", "3994_Lev1", *MASS_KEYS):
        np.testing.assert_array_equal(meta[key]["coordinate_radii"], labels)
    np.testing.assert_array_equal(raw["tau"], TAU)
    np.testing.assert_array_equal(raw["far"], FAR)
    m, nf = len(labels), len(FAR)
    fits, peaks, diagnostics = {}, {}, {}
    for tag in CONFIG:
        np.testing.assert_allclose(raw[tag + "_params"], CONFIG[tag], rtol=1e-12)
        r, x, news = [raw[tag + "_" + k] for k in ("r", "x", "news")]
        if raw[tag + "_return"] <= TAU[-1]:
            raise ValueError("Boundary return inside analysis segment")
        groups = {tag: (r[:m], news[:m])}
        if tag == "base":
            # Two ways of interpreting the nominal SXS coordinate labels
            # plus controls probing the residual bias of the far fit.
            groups.update(
                far=(r[m:m+nf], news[m:m+nf]),
                far_cut=(r[m+4:m+nf], news[m+4:m+nf]),
                tortoise=(x[-m:], news[-m:]),
                alternate_shells=(r[:m:2], news[:m:2]),
            )
        for group, (radius, fields) in groups.items():
            fits[group] = {}
            diagnostics[group] = {
                "radii": radius.tolist(), "weight_l1": {},
                "return_tau": float(raw[tag + "_return"]), "parameters": CONFIG[tag],
            }
            for n in ORDERS:
                w = intercept_weights(radius, n)
                diagnostics[group]["weight_l1"][n] = float(np.sum(abs(w)))
                # Constant radius labels: the same linear weights apply to
                # strain and its derivative. Take absolute values only later.
                fits[group][n] = CubicSpline(TAU, w @ fields, extrapolate=False)
        peak = fits[tag][2]
        coarse = TAU[np.argmax(np.abs(peak(TAU)))]
        opt = minimize_scalar(lambda t: -abs(peak(t)), bounds=(coarse - 0.5, coarse + 0.5),
                              method="bounded", options={"xatol": 1e-10})
        if not opt.success or abs(opt.x - coarse) > 0.25:
            raise RuntimeError("Failed to resolve the peak")
        for group in groups:
            peaks[group] = float(opt.x)
            diagnostics[group]["peak_tau_N2"] = float(opt.x)
    return fits, peaks, diagnostics


def paired(data, meta, fits, peaks, key, n, uc, group="base", half=2.5):
    """Evaluate both signals at exactly the same dimensionless times."""
    u = data[key + "_u"]
    y = data[key + f"_N{n}"]
    if half == 0:
        us = np.array([float(uc)])
        nr = CubicSpline(u, y, extrapolate=False)(us)
    else:
        sel = window(u, uc, half)
        us, nr = u[sel], y[sel]
    a = rms(nr) / meta[key]["eta"]
    b = rms(fits[group][n](us + peaks[group]))
    return a, b, 100 * (1 - b / a)


def comparison(data, meta, raw):
    fits, peaks, diagnostics = linear_fits(raw, meta)
    tables = {"linear_extraction": diagnostics}
    rows, by_time = [], []
    for uc in TIMES:
        t = data[PRIMARY + "_u"]
        mask = window(t, uc)
        u = t[mask]
        control = {}
        for group in ("far", "far_cut"):
            control[group] = {n: rms(fits[group][n](u + peaks[group])) for n in ORDERS}
        ref = control["far"][3]
        st = {"u_Mf": uc, "samples": len(u), "far_controls": control, "orders": {}}
        for n in ORDERS:
            a, b, e = paired(data, meta, fits, peaks, PRIMARY, n, uc)
            lev2 = paired(data, meta, fits, peaks, "3994_Lev2", n, uc)
            lev1 = paired(data, meta, fits, peaks, "3994_Lev1", n, uc)
            row = dict(u_Mf=uc, N=n, NR_over_eta=a, linear_per_eta=b, difference=a-b,
                       excess_pct=e, linear_loss_pct=100*(1-b/ref),
                       NR_over_Npk=a*meta[PRIMARY]["eta"]/meta[PRIMARY]["peaks"]["N2"]["N_pk"],
                       Lev2_excess_pct=lev2[2], Lev1_excess_pct=lev1[2])
            rows.append(row)
            # Each variation changes a single choice unless explicitly noted.
            shifts = {"Lev2": lev2[2] - e, "Lev1": lev1[2] - e}
            alternatives = {}
            for group in (*list(CONFIG)[1:], "tortoise", "alternate_shells"):
                _, alt, alt_e = paired(data, meta, fits, peaks, PRIMARY, n, uc, group=group)
                shifts[group] = alt_e - e
                alternatives[group] = alt
            for half in (0, 1.25, 5):
                v = paired(data, meta, fits, peaks, PRIMARY, n, uc, half=half)
                shifts[f"half_width_{half}"] = v[2] - e
            record = {**row, "linear_variants": alternatives, "delta_excess_pp": shifts,
                      "Lev1_NR_over_eta": lev1[0], "Lev1_linear_per_eta": lev1[1],
                      "Lev2_NR_over_eta": lev2[0], "Lev2_linear_per_eta": lev2[1]}
            if uc + 2.5 <= meta["3991_Lev3"]["u_end"]:
                other = paired(data, meta, fits, peaks, "3991_Lev3", n, uc)
                record["NR3991_over_eta"] = other[0]
                record["excess3991_pct"] = other[2]
            st["orders"][n] = record
        es = [v["excess_pct"] for v in st["orders"].values()]
        st["order_range_pct"] = [min(es), max(es)]
        st["loss_N2_using_alternative_far_fits_pct"] = {
            f"{g}_N{n}": 100 * (1 - st["orders"][2]["linear_per_eta"] / control[g][n])
            for g in control for n in ORDERS
        }
        st["NR_shift_N3_vs_N2_pct"] = 100 * (st["orders"][3]["NR_over_eta"] /
                                               st["orders"][2]["NR_over_eta"] - 1)
        st["NR_shift_N4_vs_N3_pct"] = 100 * (st["orders"][4]["NR_over_eta"] /
                                               st["orders"][3]["NR_over_eta"] - 1)
        by_time.append(st)
    tables["nr_vs_rwz_3994"] = by_time
    return tables, rows


def order_audit(data, meta):
    audit = {}
    for key, item in meta.items():
        if item["lev"] != 3:
            continue
        u = data[key + "_u"]
        out = []
        for uc in (100, 140, *TIMES, 540):
            if uc + 2.5 > u[-1]:
                continue
            mask = window(u, uc)
            row = {"u_Mf": uc}
            for label in ("N2", "N3", "N4", "P4_N2", "P4_N3", "P4_N4"):
                row[label] = rms(data[key + "_" + label][mask])
            row.update(N4_over_N2=row["N4"]/row["N2"],
                       N2_over_Npk=row["N2"]/item["peaks"]["N2"]["N_pk"])
            out.append(row)
        audit[item["sid"]] = out
    return audit


def curvature_diagnostic(data, meta):
    """Test Delta news + (Mf/M) integral Psi4 du, with signed complex modes.

    Vary both endpoints by the same offset to reduce sensitivity to a
    single sample. This is a consistency check on changes of the news,
    not an independent estimate of its absolute level or uncertainty.
    """
    u = data[PRIMARY + "_u"]
    scale = meta[PRIMARY]["Mf"]
    offsets = np.arange(-25, 26) / 10.
    out = []
    for n in ORDERS:
        news = CubicSpline(u, data[f"{PRIMARY}_N{n}"], extrapolate=False)
        ps = CubicSpline(u, data[f"{PRIMARY}_P4_N{n}"], extrapolate=False).antiderivative()
        for a, b in ((200, 300), (300, 400), (400, 480), (200, 480)):
            dn = news(b + offsets) - news(a + offsets)
            dp = scale * (ps(b + offsets) - ps(a + offsets))
            out.append(dict(N=n, interval=[a, b], news_change_rms=rms(dn),
                            integrated_Psi4_rms=rms(dp), residual_rms=rms(dn+dp),
                            residual_over_change_pct=100*rms(dn+dp)/rms(dn)))
    return out


def mass_diagnostic(data, meta):
    """Regression of magnitudes, with no identification of source terms."""
    eta = np.array([meta[k]["eta"] for k in MASS_KEYS])
    out = []
    for uc in TIMES:
        if any(uc + 2.5 > data[k + "_u"][-1] for k in MASS_KEYS):
            continue
        for n in ORDERS:
            for estimate in ("point", "rms"):
                y = []
                for k, nu in zip(MASS_KEYS, eta):
                    u, z = data[k + "_u"], data[k + f"_N{n}"]
                    sel = window(u, uc)
                    amp = abs(CubicSpline(u, z, extrapolate=False)(uc)) if estimate == "point" else rms(z[sel])
                    y.append(float(amp / nu))
                c2, c1 = np.polyfit(eta, y, 1)
                pairs = {}
                for i, j in itertools.combinations(range(3), 2):
                    slope = (y[i] - y[j]) / (eta[i] - eta[j])
                    intercept = y[i] - slope * eta[i]
                    pairs[f"q{i+1}_q{j+1}"] = 100 * 0.25 * slope / intercept
                out.append(dict(u_Mf=uc, N=n, estimator=estimate, etas=eta.tolist(), NR_over_eta=y,
                                c1=c1, c2=c2, ratio_pct=100 * 0.25 * c2/c1, pairs_pct=pairs,
                                fit_rms=rms(y - (c1 + c2 * eta))))
    return out


def decay_ringdown(data, meta):
    """Describe finite-time decay and compare to an oscillatory fit, without fitting the linear baseline."""
    key = PRIMARY
    u = data[key + "_u"]
    peak = meta[key]["peaks"]["N2"]["N_pk"]
    # A uniform grid controls the smoothing widths. Frequencies are in Mf units.
    grid = np.arange(50, int(np.floor((u[-1] - 1) * 5)) + 1) / 5.
    w0, w1 = (kerr_qnm_freq(2, 0, j, 0.) for j in (0, 1))
    freqs = [w0, -np.conj(w0), w1, -np.conj(w1)]
    results = {}
    for n in ORDERS:
        mode = data[key + f"_N{n}"]
        news = CubicSpline(u, mode, extrapolate=False)(grid)
        p, sg = tail_exponent(grid, abs(news))
        filt_u, filtered, shift = apply_rational_filter(grid, news, freqs)
        modes = {}
        for lo, hi in ((15, 75), (20, 80), (25, 85)):
            c, _, _ = fit_qnms_varpro(grid, news, freqs, lo, hi)
            modes[lo] = sum(a * np.exp(-1j*w*(u-lo)) for a, w in zip(c, freqs))
        samples = []
        for uc in (80, 100, 120, 140, *TIMES):
            mask = window(u, uc)
            i = int(np.searchsorted(grid, uc))
            q = rms(modes[20][mask])
            rem = rms((mode - modes[20])[mask])
            f = rms(CubicSpline(filt_u, filtered, extrapolate=False)(u[mask]))
            varied = [rms((mode - v)[mask]) / peak for v in modes.values()]
            samples.append({
                "u_Mf": uc, "raw_over_Npk": rms(mode[mask])/peak, "QNM_over_Npk": q/peak,
                "residual_over_Npk": rem/peak, "residual_over_QNM": rem/q,
                "residual_fit_window_range_over_Npk": [min(varied), max(varied)],
                "rational_filter_over_Npk": f/peak, "p_raw": p[i], "p_sg": sg[i],
                "news_log_slope_sg": sg[i] - 1,
            })
        results[n] = {"filter_shift": shift, "samples": samples}
    return results


def compute():
    data, raw = read_npz("nr_samples.npz"), read_npz("rwz_samples.npz")
    meta = json.loads((HERE / "nr_metadata.json").read_text())
    results, rows = comparison(data, meta, raw)
    results["curvature_check_3994"] = curvature_diagnostic(data, meta)
    results["eta_scaling"] = mass_diagnostic(data, meta)
    results["decay_ringdown_3994"] = decay_ringdown(data, meta)
    return results, rows, order_audit(data, meta)


def serialize(results, rows, audit):
    output = io.StringIO()
    writer = csv.DictWriter(output, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    return {
        "results_headon_sep.json": json.dumps(results, indent=2, allow_nan=False) + "\n",
        "results_extrap_audit.json": json.dumps(audit, indent=2, allow_nan=False) + "\n",
        "comparison.csv": output.getvalue(),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--print-only", action="store_true", help="do not replace tables")
    args = parser.parse_args()
    results, rows, audit = compute()
    print("3994: matched E_N (%) and linear N=2 loss relative to far N=3 (%)")
    print("    u       E_2       E_3       E_4      loss")
    for r in results["nr_vs_rwz_3994"]:
        print(f"{r['u_Mf']:5d}", *(f"{x['excess_pct']:9.3f}" for x in r["orders"].values()),
              f"{r['orders'][2]['linear_loss_pct']:9.3f}")
    for row in results["eta_scaling"]:
        if row["u_Mf"] == 400:
            print(f"q=1,2,3 diagnostic at 400: N={row['N']}, {row['estimator']}, {row['ratio_pct']:.3f}%")
    for sid, t in (("3873", 140), ("1136", 300), ("2527", 300)):
        entry = next(r for r in audit[sid] if r["u_Mf"] == t)
        print(f"{sid}, u={t}, N4/N2 = {entry['N4_over_N2']:.4f}")
    if not args.print_only:
        for name, text in serialize(results, rows, audit).items():
            (HERE / name).write_text(text)
            print("Wrote", name)


if __name__ == "__main__":
    main()
