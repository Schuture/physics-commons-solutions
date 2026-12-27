#!/usr/bin/env python3
"""Reconstruct the longer-preparation check for the unrestricted crossing.

Read only the separate validation runs. Replace selected archived points in memory
to measure their leverage. No run is added to the primary summary table.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from analyze import interp_crossing_and_slope, load_runs, retained_points, summarize_groups
from run_sweep import VALIDATION_RUNS

HERE = Path(__file__).resolve().parent
RAW = HERE / "data" / "endpoint"
RULE = (512, "power3", 0.2, 0., 0., 0)


def read_runs(raw):
    groups = load_runs(raw)
    expected = {RULE+(phi,): (eq, prod, seeds) for phi, eq, prod, seeds in VALIDATION_RUNS}
    if set(groups) != set(expected):
        raise ValueError(f"Expected only {list(expected)}, found {list(groups)}")
    for key, runs in groups.items():
        eq, prod, seeds = expected[key]
        if sorted(m["seed"] for m, *_ in runs) != sorted(seeds):
            raise ValueError(f"Expected exactly the seeds {seeds} at {key}")
        for m, curve, gaps, _ in runs:
            if (m["eq_sweeps"], m["prod_sweeps"]) != (eq, prod):
                raise ValueError("Preparation or production length differs from the run schedule")
            assert m["n_free"] == m["N"] and m["dmax_swap"] == 0
            assert abs(m["delta"] - 0.23) < 1.e-4 and m["stratified"] == 1
            assert m["n_struct"] == 30 and Path(gaps).is_file()
            assert curve.lag.is_monotonic_increasing and curve.lag.is_unique and (curve.cnt > 0).all()
            assert curve.lag.min() == 1 and 0.9*m["prod_sweeps"] <= curve.lag.max() <= m["prod_sweeps"]
            assert np.isfinite(curve.fs1_all).all()
            np.testing.assert_allclose(curve.fs1_all, curve.fs1_free)
            np.testing.assert_allclose(curve.msd_all, curve.msd_free)
            assert np.isfinite(m["k1_eff"]) and abs(m["k1_eff"] - 2*np.pi) < 0.06
    return groups


def slope_table(profile, series, archive):
    """Refit each time definition directly against each coordinate."""
    rows = []
    for name, time in (("KWW", "log10_tau1"), ("1/e", "log10_tau1_1e")):
        for t in (5.3, 5.5, 5.7):
            data = series.dropna(subset=[time])
            row = {"profile": profile, "time": name, "target": t,
                   "max_log_time": data[time].max(), "bracketed": data[time].min() <= t <= data[time].max()}
            for sym, col in [("phi", "phi"), ("Z", "Z_exp"), ("Zb", "Z_BMCSL")]:
                fit = interp_crossing_and_slope(data[col].values, data[time].values, t)
                row[f"{sym}_g"] = fit["xg_pchip"] if fit else np.nan
                row[f"{sym}_g_quad"] = fit["xg_quad"] if fit else np.nan
                for method in ["quad", "pchip", "lin"]:
                    row[f"m_{sym}_{method}"] = fit[f"m_{method}"] if fit else np.nan
            # Separate the leverage of a different contact estimate from a
            # change in relaxation time. These are diagnostic combinations.
            for label, z, y in (("time_only", archive.Z_exp, series[time]),
                                ("pressure_only", series.Z_exp, archive[time])):
                fit = interp_crossing_and_slope(z.to_numpy(), y.to_numpy(), t)
                row[f"m_Z_quad_{label}"] = fit["m_quad"] if fit else np.nan
            rows.append(row)
    return rows


def direct_halves(runs):
    """Find the first observed 1/e crossing in each half without a decay fit."""
    times = []
    for col in ("fs1_h1", "fs1_h2"):
        series = pd.concat([curve.set_index("lag")[col] for _, curve, *_ in runs],
                           axis=1).mean(axis=1).dropna().sort_index()
        y, x = series.to_numpy(), np.log(series.index.to_numpy())
        intervals = np.flatnonzero((y[:-1] > np.exp(-1)) & (y[1:] <= np.exp(-1)))
        if intervals.size:
            i = intervals[0]
            weight = (y[i]-np.exp(-1))/(y[i]-y[i+1])
            times.append(np.exp(x[i] + weight*(x[i+1] - x[i])))
        else:
            times.append(np.nan)
    return times[0], times[1], times[1]/times[0]


def calculate(groups):
    pts = retained_points(pd.read_csv(HERE/"data"/"summary_points.csv", float_precision="round_trip"))
    series = pts.query("N==512 and dist=='power3' and p_swap==0.2 and f_R==0 and f_P==0 and mmsd==0")
    assert len(series) == 7 and series.phi.max() == 0.628
    series = series.set_index("phi", drop=False)
    replacements, profiles, cases = {}, [], {}
    for key, runs in sorted(groups.items()):
        phi = key[-1]
        assert phi in (0.615, 0.628)
        old = series.loc[phi]
        profiles.append(("archive", None, old))
        name = f"replace_{phi:.3f}"
        for run in runs:
            m, curve, gaps, _ = run
            single = summarize_groups({key: [run]}, n_boot=0)
            # Cross-check the first 1/e crossing and the contact extrapolation
            # directly against the released trajectory summaries.
            below = np.flatnonzero(curve.fs1_all.to_numpy() <= np.exp(-1))
            if len(below):
                j = below[0]
                assert j > 0
                pair = curve.iloc[[j, j-1]]
                log_cross = np.interp(np.exp(-1), pair.fs1_all, np.log10(pair.lag))
                np.testing.assert_allclose(single.log10_tau1_1e.item(), log_cross)
            else:
                assert pd.isna(single.tau1_1e.item())
            bins = pd.read_csv(gaps).query("type == 'gap' and x < 0.02")
            np.testing.assert_allclose(bins.x, (np.arange(10) + 0.5)*0.002)
            x, y = bins.x.to_numpy(), np.log(bins.val.to_numpy())
            slope = np.dot(x-x.mean(), y-y.mean()) / np.sum((x-x.mean())**2)
            np.testing.assert_allclose(single.Z_exp.item(), 1 + np.exp(y.mean()-slope*x.mean()))
            new = single.iloc[0]
            assert np.isclose(new.Z_BMCSL, old.Z_BMCSL)
            label = f"seed_{m['seed']}" if len(runs) > 1 else name
            profiles.append((label, m["seed"], new))
            cases[label] = {phi: new}
        if len(runs) > 1:
            # Refit the pooled decay from only the equally long new runs.
            # Never average estimates of tau or mix in the archive.
            new = summarize_groups({key: runs}, n_boot=0).iloc[0]
            profiles.append((name, None, new))
            cases[name] = {phi: new}
        replacements[phi] = new

    checks = []
    fields = ("phi", "n_runs", "eq_max", "max_prod", "fs1_min", "end_lag", "tau1",
              "log10_tau1", "tau1_1e", "log10_tau1_1e", "beta1", "tau_h1", "tau_h2",
              "aging_ratio", "Z_exp", "Z_lin", "Z_BMCSL", "dl_free", "acc_t", "acc_sw")
    for profile, seed, point in profiles:
        runs = groups[RULE + (point.phi,)]
        if seed is not None:
            runs = [r for r in runs if r[0]["seed"] == seed]
        h1, h2, ratio = direct_halves(runs) if profile != "archive" else (np.nan,)*3
        checks.append({"profile": profile, "seed": seed, **{col: point[col] for col in fields},
                       "tau_h1_1e": h1, "tau_h2_1e": h2, "aging_ratio_1e": ratio,
                       "eq_max_over_tau": point.eq_max / point.tau1,
                       "prod_max_over_tau": point.max_prod / point.tau1})
    slopes = slope_table("archive", series, series)
    if len(replacements) == 2:
        cases["replace_both"] = replacements
        # Test every lower/upper pairing. The refits share trajectories and
        # are not independent replicates.
        lower = [(s, p) for _, s, p in profiles if s is not None and p.phi == 0.615]
        upper = [(s, p) for _, s, p in profiles if s is not None and p.phi == 0.628]
        for ls, lp in lower:
            for us, up in upper:
                cases[f"pair_{ls}_{us}"] = {lp.phi: lp, up.phi: up}
    for name, updates in cases.items():
        modified = series.copy()
        for phi, point in updates.items():
            for col in ("Z_exp", "Z_BMCSL", "log10_tau1", "log10_tau1_1e"):
                modified.loc[phi, col] = point[col]
        slopes.extend(slope_table(name, modified, series))
    table = pd.DataFrame(slopes)
    # The unchanged archive must give the same answer as the main analysis.
    archived = pd.read_csv(HERE / "data" / "summary_fragility.csv")
    main = archived.query("N==512 and dist=='power3' and p_swap==0.2 and f_R==0 and f_P==0 and mmsd==0")
    for row in table.query("profile=='archive' and time=='KWW'").itertuples():
        ref = main.loc[main.log10_tau_star == row.target].iloc[0]
        for field in ("phi_g", "phi_g_quad", "m_phi_quad", "m_Z_quad", "m_Zb_quad"):
            np.testing.assert_allclose(getattr(row, field), ref[field])
    return pd.DataFrame(checks), table


def check_or_write(tables, out, check):
    out = Path(out)
    if not check:
        out.mkdir(parents=True, exist_ok=True)
    for name, frame in zip(("endpoint_points", "endpoint_slopes"), tables):
        path = out / f"{name}.csv"
        if check:
            pd.testing.assert_frame_equal(pd.read_csv(path), frame,
                                          check_exact=False, rtol=2.e-6, atol=1.e-7)
        else:
            frame.to_csv(path, index=False)
    pts, slopes = tables
    print(pts[["profile", "phi", "eq_max", "max_prod", "eq_max_over_tau", "log10_tau1",
               "log10_tau1_1e", "aging_ratio", "Z_exp"]].round(5).to_string(index=False))
    print(slopes.loc[(slopes.time == "KWW") & (slopes.target >= 5.5),
                     ["profile", "target", "phi_g", "m_phi_quad", "m_Z_quad", "m_Zb_quad"]]
          .round(5).to_string(index=False))


def plot_decays(groups, points, path):
    """Show how much of each decay is observed in each production half."""
    from plot_results import plt, INK, GRAY
    from analyze import kww
    samples = [run for _, runs in sorted(groups.items()) for run in runs]
    rows = 2 if len(samples) == 4 else 1
    cols = len(samples) // rows
    fig, axes = plt.subplots(rows, cols, figsize=(5.1*cols, 3.55*rows+0.5),
                             squeeze=False, sharey=True)
    for ax, (m, curve, *_) in zip(axes.flat, samples):
        phi, seed = m["phi"], m["seed"]
        point = points.loc[(points.phi == phi) & (points.seed == seed)].iloc[0]
        ax.set_title(fr"$\phi={phi:.3f}$    Seed {seed}", loc="left", pad=10)
        ax.text(0.98, 0.94, fr"$\tau_{{h_2}} / \tau_{{h_1}} = {point.aging_ratio:.3f}$",
                transform=ax.transAxes, ha="right", va="top", color=GRAY)
        ax.set_xscale("log")
        ax.set_xlabel("Lag (sweeps)")
        ax.set_xlim(1000, 3.e6)
        ax.set_ylim(-0.035, 1.025)
        ax.grid(axis="y")
        ax.axhline(np.exp(-1), lw=0.9, color=GRAY, ls=":")
        ax.text(1180, np.exp(-1)+0.018, r"$1/e$", color=GRAY, fontsize=9)
        for name, label, c, marker in [("fs1_h1", "First half", "#00786e", "^"),
                                       ("fs1_h2", "Second half", "#bb4b14", "s")]:
            ax.plot(curve.lag, curve[name], color=c, marker=marker, lw=1.3,
                    ms=3.4, markevery=2, label=label)
        ax.plot(curve.lag, curve.fs1_all, ls="none", marker="o", ms=3.6,
                color=INK, mfc="white", mew=0.95, label="Full run")
        lags = np.geomspace(1000, curve.lag.max(), 250)
        ax.plot(lags, kww(lags, point.tau1, point.beta1), lw=1.5, ls="--", color=INK,
                label="Full-run fit")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$F_s(k_1,t)$")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, ncol=4, loc="lower center", bbox_to_anchor=(0.5, 0.005))
    fig.tight_layout(rect=(0, 0.09/rows, 1, 1), w_pad=2, h_pad=1.5)
    path.parent.mkdir(exist_ok=True, parents=True)
    fig.savefig(path, facecolor="white")
    plt.close(fig)


def verify_report(tables):
    """Compare numerical values in the separate JSON check with the refits."""
    result = json.loads((HERE / "result.json").read_text())["endpoint_check"]
    assert not result["included_in_primary_pool"] and result["log10_tau_star"] == 5.5
    pts, slopes = tables
    fits = slopes.query("time == 'KWW' and target == 5.5").set_index("profile")
    measured = pts.query("profile != 'archive'").set_index("profile")
    checks = result["substitutions"]
    assert sorted(measured.index) == sorted(d["profile"] for d in checks)
    for d in checks:
        pt = measured.loc[d["profile"]]
        assert d["seed"] == (None if pd.isna(pt.seed) else pt.seed)
        assert (d["phi"], d["n_runs"]) == (pt.phi, pt.n_runs)
        assert (d["eq_sweeps"], d["prod_sweeps"]) == (pt.eq_max, pt.max_prod)
        assert d["eq_over_tau"] == round(float(pt.eq_max_over_tau), 2)
        assert d["log10_tau_alpha"] == round(float(pt.log10_tau1), 4)
        assert d["aging_ratio"] == round(float(pt.aging_ratio), 3)
        assert d["Z_exp"] == round(float(pt.Z_exp), 3)
    for d in checks + [dict(profile="replace_both", **result["both_densities"])]:
        fit = fits.loc[d["profile"]]
        for field in ("m_phi", "m_Z"):
            assert d[field] == round(float(fit[field + "_quad"]), 2)
    if "four_pairings" in result:
        paired = fits.loc[fits.index.str.startswith("pair_")]
        assert len(paired) == 4
        for name in ("m_phi", "m_Z"):
            vals = paired[name + "_quad"]
            assert result["four_pairings"][name + "_range"] == [
                round(float(vals.min()), 2), round(float(vals.max()), 2)]
    print("Endpoint refits and reported values checked.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw", type=Path, default=RAW)
    ap.add_argument("--out", type=Path, default=HERE / "data")
    ap.add_argument("--check", action="store_true", help="validate existing summaries without writing")
    args = ap.parse_args()
    groups = read_runs(args.raw)
    tables = calculate(groups)
    check_or_write(tables, args.out, args.check)
    parent = HERE / "figures" if args.out.resolve() == HERE / "data" else args.out
    path = parent / "fig5_endpoint_decays.png"
    if args.check:
        assert path.read_bytes().startswith(b"\x89PNG")
        if args.out.resolve() == HERE / "data":
            verify_report(tables)
    else:
        plot_decays(groups, tables[0], path)


if __name__ == "__main__":
    main()
