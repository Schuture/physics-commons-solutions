#!/usr/bin/env python3
"""Offline numerical and consistency checks. No downloads or file writes."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import numpy as np
from numpy.polynomial import chebyshev
from scipy.interpolate import CubicSpline

import compare_orders as co
import exterior_control
import identifiability
import verify_tables

HERE = Path(__file__).resolve().parent


def reject(value):
    raise ValueError(f"Nonstandard JSON number {value}")


def read_json(name):
    return json.loads((HERE/name).read_text(), parse_constant=reject)


def same_tree(a, b, path=""):
    """Compare all stored fields, allowing small differences across math libraries."""
    if isinstance(a, dict):
        assert set(a) == set(b), path
        for key in a:
            same_tree(a[key], b[key], f"{path}/{key}")
    elif isinstance(a, list):
        assert len(a) == len(b), path
        for i, (v, w) in enumerate(zip(a, b)):
            same_tree(v, w, f"{path}/{i}")
    elif isinstance(a, float):
        # Some fields subtract almost identical percentages.
        tol = 2e-6 if "/delta_excess_pp/" in path else 2e-11
        if not np.isclose(a, b, rtol=2e-6, atol=tol):
            raise AssertionError((path, a, b))
    else:
        assert a == b, path


def independent_comparison(out, meta, data, raw, report):
    """Check all 24 matches with another basis and order of operations.

    For the baseline we first interpolate EACH observer onto the NR sampling
    times, then solve the extrapolation problem with Chebyshev columns. The
    production implementation interpolates the inverse-radius intercept.
    """
    tau, field, radius = raw["tau"], raw["base_news"], raw["base_r"]
    m = raw["labels"].size
    assert m == 24 and len(raw["far"]) == 14
    assert report["order"] == [2, 3, 4] and report["NR_level"] == "Lev3"
    assert set(report["NR_resolution_excess_pct"]) == {"400", "480"}
    np.testing.assert_allclose(radius + 2*np.log(radius/2-1), raw["base_x"], atol=1e-11)
    np.testing.assert_allclose(radius[:m], raw["labels"], atol=0.101, rtol=0)
    assert np.all(np.diff(tau) > 0)
    key = "3994_Lev3"
    for lev in (1, 2, 3):
        name = f"3994_Lev{lev}"
        np.testing.assert_array_equal(meta[name]["coordinate_radii"], raw["labels"])
        assert set(meta[name]["peaks"]) >= {"N2", "N3", "N4"}
    u, eta = data[key + "_u"], meta[key]["eta"]
    assert abs(eta-.25) < 1e-12
    assert u[np.argmax(data[key + "_norm"])] == 0
    np.testing.assert_allclose(np.max(data[key + "_norm"]), meta[key]["peaks"]["N2"]["N_pk"])

    def fit(r, signals, n):
        inv = 1 / r
        scale = (max(inv) - min(inv))/2
        center = (max(inv) + min(inv))/2
        cols = chebyshev.chebvander((inv-center)/scale, n)
        coeffs = np.linalg.lstsq(cols, signals, rcond=None)[0]
        return chebyshev.chebval(-center/scale, coeffs)

    # Solve for the stationary points of the spline directly.
    interpolant = CubicSpline(tau, fit(radius[:m], field[:m], 2), extrapolate=False)
    candidates = interpolant.derivative().roots(extrapolate=False)
    t0 = candidates[np.argmax(abs(interpolant(candidates)))]
    np.testing.assert_allclose(t0, out["linear_extraction"]["base"]["peak_tau_N2"], atol=1e-5, rtol=0)
    obs = CubicSpline(tau, field.T, extrapolate=False)
    checked = 0
    for time in out["nr_vs_rwz_3994"]:
        uc = time["u_Mf"]
        selected = (u >= uc-2.5) & (u <= uc+2.5)
        count = np.count_nonzero(selected)
        assert count == time["samples"]
        finite = obs(t0 + u[selected]).T
        assert np.isfinite(finite).all()
        levels = report["NR_resolution_excess_pct"].get(str(uc))
        far = slice(m, m+len(raw["far"]))
        ref = np.linalg.norm(fit(radius[far], finite[far], 3))/np.sqrt(count)
        np.testing.assert_allclose(ref, time["far_controls"]["far"]["3"], atol=0, rtol=5e-7)
        for n in (2, 3, 4):
            row = time["orders"][str(n)]
            a = np.linalg.norm(data[f"{key}_N{n}"][selected])/np.sqrt(count)/eta
            b = np.linalg.norm(fit(radius[:m], finite[:m], n))/np.sqrt(count)
            e = 100*(a-b)/a
            np.testing.assert_allclose([a, b], [row["NR_over_eta"], row["linear_per_eta"]],
                                       atol=0, rtol=5e-7)
            np.testing.assert_allclose([e, 100*(ref-b)/ref], [row["excess_pct"], row["linear_loss_pct"]],
                                       atol=5e-5, rtol=0)
            for lev in (1, 2):
                tag = f"3994_Lev{lev}"
                times = data[f"{tag}_u"]
                keep = np.abs(times-uc) <= 2.5
                lower = data[f"{tag}_N{n}"][keep]
                obs_low = obs(times[keep]+t0).T
                estimate = 100*(1 - meta[tag]["eta"] * np.linalg.norm(fit(radius[:m], obs_low[:m], n))
                                / np.linalg.norm(lower))
                np.testing.assert_allclose(estimate, row[f"Lev{lev}_excess_pct"], atol=5e-5, rtol=0)
                if levels is not None:
                    assert round(estimate, 1) == levels[f"Lev{lev}"][n-2]
            if levels is not None:
                assert round(e, 1) == levels["Lev3"][n-2]
            if f"excess_pct_u{uc}" in report:
                assert round(e, 1) == report[f"excess_pct_u{uc}"][n-2]
            if str(uc) in report["N2_linear_loss_pct_relative_to_control"] and n == 2:
                assert round(100*(ref-b)/ref, 1) == report["N2_linear_loss_pct_relative_to_control"][str(uc)]
            assert ("NR3991_over_eta" in row) == (uc + 2.5 <= meta["3991_Lev3"]["u_end"])
            if "NR3991_over_eta" in row:
                times = data["3991_Lev3_u"]
                keep = abs(times-uc) <= 2.5
                values = data[f"3991_Lev3_N{n}"][keep]
                signals = obs(times[keep]+t0).T
                estimate = 100*(1 - meta["3991_Lev3"]["eta"] *
                                np.linalg.norm(fit(radius[:m], signals[:m], n))/np.linalg.norm(values))
                np.testing.assert_allclose(estimate, row["excess3991_pct"], atol=5e-5, rtol=0)
                if uc == 400:
                    assert round(estimate, 1) == [32.4, 35.2, 36.5][n-2]
            checked += 1
    assert checked == 24
    print(f"PASS  Independent fits for {checked} comparisons at three NR resolutions, plus 3991")


def curvature_check(out, meta, data):
    """Check the spline antiderivatives by Gauss quadrature over native intervals."""
    key = "3994_Lev3"
    u = data[key+"_u"]
    for row in out["curvature_check_3994"]:
        n = row["N"]
        a, b = row["interval"]
        p = CubicSpline(u, data[f"{key}_P4_N{n}"], extrapolate=False)
        h = CubicSpline(u, data[f"{key}_N{n}"], extrapolate=False)
        delta = np.linspace(-2.5, 2.5, 51)
        dn = h(b+delta) - h(a+delta)
        integral = []
        for start, stop in zip(a+delta, b+delta):
            knots = np.r_[start, u[(u>start) & (u<stop)], stop]
            mid, half = (knots[1:]+knots[:-1])/2, np.diff(knots)/2
            value = np.dot(half, p(mid-half/np.sqrt(3))+p(mid+half/np.sqrt(3)))
            integral.append(meta[key]["Mf"]*value)
        ratio = 100*np.linalg.norm(dn + np.asarray(integral))/np.linalg.norm(dn)
        np.testing.assert_allclose(ratio, row["residual_over_change_pct"], atol=2e-5, rtol=0)
    print("PASS  Integrated curvature check by independent quadrature")


def slopes(out, report, data):
    # A centered first-degree Savitzky-Golay smoother has uniform weights
    # in the interior. Direct averaging provides an independent slope check.
    u = data["3994_Lev3_u"]
    grid = np.arange(50, 2751)/5
    def avg(a, w):
        return np.convolve(a, np.ones(w)/w, "same")

    for n in (2, 3, 4):
        amplitude = abs(CubicSpline(u, data[f"3994_Lev3_N{n}"])(grid))
        smoothed = avg(avg(amplitude, 101), 31)
        slope = avg(np.gradient(np.log(smoothed), np.log(grid)), 101)
        samples = out["decay_ringdown_3994"][str(n)]["samples"]
        for row in samples:
            uc = row["u_Mf"]
            if uc < 150:
                continue
            value = float(slope[np.searchsorted(grid, uc)])
            np.testing.assert_allclose(value, row["news_log_slope_sg"], atol=1e-9, rtol=0)
            if n == 2 and str(uc) in report["N2_smoothed_news_log_slope"]:
                assert round(value, 2) == report["N2_smoothed_news_log_slope"][str(uc)]
    print("PASS  Independent centered-window check of the news slopes")


def diagnostics(audit, meta, data, out, report):
    sxs = read_json("results_sxs.json")
    cce = read_json("results_cce.json")
    assert set(sxs) == set(read_json("sxs_catalog.json")) and len(sxs) == 34
    assert set(cce) == set(read_json("cce_catalog.json")) and len(cce) == 6
    for sid, table in audit.items():
        key = sid+"_Lev3"
        u = data[key + "_u"]
        saved = {r["u_Mf"]: r for r in sxs[sid]["checkpoints"]}
        for row in table:
            uc = row["u_Mf"]
            assert uc+2.5 <= max(u)
            selected = abs(u-uc) <= 2.5
            for tag in ("N2", "N3", "N4", "P4_N2", "P4_N3", "P4_N4"):
                z = data[key+"_"+tag][selected]
                np.testing.assert_allclose(np.linalg.norm(z)/np.sqrt(z.size), row[tag], atol=0, rtol=1e-11)
            np.testing.assert_allclose(row["N4"]/row["N2"], row["N4_over_N2"], rtol=1e-11)
            if uc in saved:
                np.testing.assert_allclose(row["N2"], saved[uc]["N20"], atol=1e-13, rtol=2e-8)
            if sid == "3994" and str(uc) in report["N2_NR_over_peak"]:
                assert float(f"{row['N2_over_Npk']:.4g}") == report["N2_NR_over_peak"][str(uc)]
    for sid, epoch, expected in (("3873", 140, 3.92), ("1136", 300, 4.16), ("2527", 300, 10.49)):
        row = next(x for x in audit[sid] if x["u_Mf"] == epoch)
        assert round(row["N4_over_N2"], 2) == expected
    for sid, record in cce.items():
        uc = 140 if "q1" in sid else 120
        row = next(r for r in record["checkpoints"] if r["u_Mf"] == uc)
        np.testing.assert_allclose(row["N20"]/record["N_pk"], row["N20_over_Npk"])
        assert row["dR20_amp"] > row["dL20_amp"]
    with (HERE / "results_summary.csv").open(newline="") as f:
        summary = list(csv.DictReader(f))
    assert {r["sid"] for r in summary} == set(sxs)
    for row in summary:
        checks = {r["u_Mf"]: r for r in sxs[row["sid"]]["checkpoints"]}
        for t in (140, 200, 300, 400):
            value = row[f"N20_over_Npk_u{t}"]
            if t not in checks:
                assert value == ""
            else:
                np.testing.assert_allclose(float(value), checks[t]["N20_over_Npk"], rtol=1e-12)
    print(f"PASS  {len(audit)} order audits, {len(sxs)} SXS and {len(cce)} CCE diagnostic entries")
    end = min(meta[k]["u_end"] for k in co.MASS_KEYS)
    assert max(x["u_Mf"] for x in out["eta_scaling"]) == 450 and end < 480
    assert all(x["u_Mf"] + 2.5 <= end for x in out["eta_scaling"])
    try:
        co.window(data["3991_Lev3_u"], 480)
    except ValueError:
        pass
    else:
        raise AssertionError("Out-of-range checkpoint accepted")
    check = identifiability.run(verbose=False)
    for row in out["eta_scaling"]:
        if row["u_Mf"] == 400:
            np.testing.assert_allclose(row["ratio_pct"], check[(row["N"],row["estimator"])], atol=1e-9)
    print("PASS  Common time domain, regression and non-identifiability certificate")


def main():
    if not __debug__:
        raise RuntimeError("Run the checks without python -O")
    for path in HERE.glob("*.json"):
        read_json(path.name)
    out = read_json("results_headon_sep.json")
    audit = read_json("results_extrap_audit.json")
    report = read_json("result.json")["observable"]
    meta = read_json("nr_metadata.json")
    data, raw = co.read_npz("nr_samples.npz"), co.read_npz("rwz_samples.npz")
    independent_comparison(out, meta, data, raw, report)
    slopes(out, report, data)
    curvature_check(out, meta, data)
    diagnostics(audit, meta, data, out, report)
    exterior = exterior_control.compute()
    same_tree(exterior, read_json("results_exterior.json"))
    for r in exterior["runs"][0]["measurements"]:
        uc = str(r["u_Mf"])
        quoted = report["N2_linear_loss_pct_relative_to_exterior"]
        if uc in quoted:
            assert round(r["loss_N2_pct"], 2) == quoted[uc]
    print("PASS  Exterior propagation, flat quadrupole convergence and linear bias")
    rebuilt, rows, audited = co.compute()
    same_tree(json.loads(json.dumps(rebuilt, allow_nan=False)), out)
    same_tree(audited, audit)
    with (HERE/"comparison.csv").open(newline="") as f:
        stored = [{k: float(v) for k, v in r.items()} for r in csv.DictReader(f)]
    same_tree(rows, stored)
    print("PASS  Offline reconstruction of the comparison, order audit and comparison.csv")
    verify_tables.run()


if __name__ == "__main__":
    main()
