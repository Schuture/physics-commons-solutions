#!/usr/bin/env python3
"""Primary paired comparisons and sensitivity to the slope definition.

Only compare a reference time when both rules bracket it. Percentages use
unrounded slopes. Errors propagated in quadrature assume independent groups.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from analyze import DEFAULT_PREFIX, interp_crossing_and_slope, retained_points


def primary(df):
    return df.loc[
        (df["N"] == 512) & (df["dist"] == "power3") & (df["mmsd"] == 0)
        & (df["f_R"] == 0) & df["f_P"].isin([0.0, 0.5, 0.8])
    ].copy()


def primary_and_mmsd(df):
    return df.loc[
        (df["N"] == 512) & (df["dist"] == "power3") & (df["f_R"] == 0)
        & (
            ((df["mmsd"] == 0) & df["f_P"].isin([0.0, 0.5, 0.8]))
            | ((df["mmsd"] == 1) & (df["f_P"] == 0.5))
        )
    ].copy()


def comparisons(raw, relative):
    rows = []
    for clock, frame, target_col, metrics in [
        ("sweeps", primary_and_mmsd(raw), "log10_tau_star", ["phi", "Z", "Zb"]),
        ("relative", primary_and_mmsd(relative), "log10_rel_star", ["phi", "Z"]),
    ]:
        suffix = "" if clock == "sweeps" else "_rel"
        for t, sub in frame.groupby(target_col):
            data = sub.set_index(["f_P", "mmsd"])
            if (0.0, 0) not in data.index:
                continue
            for fp, mmsd in ((0.5, 0), (0.5, 1), (0.8, 0)):
                if (fp, mmsd) not in data.index:
                    continue
                for metric in metrics:
                    col = f"m_{metric}{suffix}"
                    a, b = data.loc[(fp, mmsd)], data.loc[(0.0, 0)]
                    va, vb = a[col + "_quad"], b[col + "_quad"]
                    sa, sb = a[col + "_se"], b[col + "_se"]
                    if not np.isfinite([va, vb]).all():
                        continue
                    delta = va - vb
                    sd = np.hypot(sa, sb)
                    rows.append({
                        "clock": clock, "target": t, "f_P": fp, "mmsd": mmsd,
                        "metric": col, "baseline": vb, "baseline_se": sb,
                        "restricted": va, "restricted_se": sa,
                        "difference": delta, "difference_se": sd,
                        "percent": 100 * delta / vb,
                        "difference_over_se": delta / sd if sd > 0 else np.nan,
                    })
    return pd.DataFrame(rows)


def sensitivity(points):
    """Use the same crossings and input rows for repeatable estimator checks."""
    rows = []
    groups = primary_and_mmsd(points).dropna(subset=["log10_tau1"]).groupby(["f_P", "mmsd"])
    for (fp, mmsd), sub in groups:
        sub = sub.sort_values("phi").copy()
        sub["h1"], sub["h2"] = np.log10(sub["tau_h1"]), np.log10(sub["tau_h2"])
        for target in (5.0, 5.3, 5.5, 5.7):
            methods = [
                # label, time column, number of points, slope method, Z column
                ("quadratic_5", "log10_tau1", 5, "quad", "Z_exp"),
                ("quadratic_4", "log10_tau1", 4, "quad", "Z_exp"),
                ("quadratic_3", "log10_tau1", 3, "quad", "Z_exp"),
                ("pchip", "log10_tau1", None, "pchip", "Z_exp"),
                ("secant", "log10_tau1", None, "lin", "Z_exp"),
                ("crossing_1e", "log10_tau1_1e", 5, "quad", "Z_exp"),
                ("k2", "log10_tau2", 5, "quad", "Z_exp"),
                ("first_half", "h1", 5, "quad", "Z_exp"),
                ("second_half", "h2", 5, "quad", "Z_exp"),
                ("linear_contact", "log10_tau1", 5, "quad", "Z_lin"),
                ("quadratic_contact", "log10_tau1", 5, "quad", "Z_quad"),
            ]
            if fp == 0 and mmsd == 0:
                methods.append(("omit_0.628", "log10_tau1", 5, "quad", "Z_exp"))
            if fp == 0.5 and mmsd == 0:
                methods.append(("window_0.50_0.585", "log10_tau1", 5, "quad", "Z_exp"))
            for label, time, n, fit, pressure in methods:
                data = sub.dropna(subset=[time, pressure])
                if label == "omit_0.628":
                    data = data.loc[data["phi"] < 0.628]
                elif label == "window_0.50_0.585":
                    data = data.loc[data["phi"].isin([0.50, 0.53, 0.55, 0.57, 0.585])]
                if n:
                    near = (data[time] - target).abs().nsmallest(n).index
                    data = data.loc[near].sort_values("phi")
                row = {"target": target, "f_P": fp, "mmsd": mmsd, "method": label,
                       "time": time, "pressure": pressure, "max_log_time": data[time].max()}
                for key, column in (("phi", "phi"), ("Z", pressure), ("Zb", "Z_BMCSL")):
                    result = interp_crossing_and_slope(
                        data[column].to_numpy(), data[time].to_numpy(), target)
                    row[f"{key}_g"] = result[f"xg_{fit}"] if result else np.nan
                    row[f"m_{key}"] = result[f"m_{fit}"] if result else np.nan
                rows.append(row)
    return pd.DataFrame(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--prefix", default=DEFAULT_PREFIX)
    args = ap.parse_args()

    def read(name):
        return pd.read_csv(f"{args.prefix}_{name}.csv", float_precision="round_trip")

    points = retained_points(read("points"))
    raw, rel = read("fragility"), read("fragility_rel")
    paired, variants = comparisons(raw, rel), sensitivity(points)
    paired.to_csv(args.prefix + "_comparisons.csv", index=False)
    variants.to_csv(args.prefix + "_sensitivity.csv", index=False)

    print("Differences relative to f_P=0, conditional on fixed pressure and fit method")
    main = paired.loc[((paired.clock == "sweeps") & (paired.target >= 4.5))
                      | ((paired.clock == "relative") & (paired.target >= 1.6))]
    print(main.round(4).to_string(index=False))
    print("\nSensitivity at log10(tau*)=5.5 (mmsd=0). A blank indicates a missing crossing.")
    focus = variants.loc[(variants.target == 5.5) & (variants.mmsd == 0)]
    print(focus.pivot(index="method", columns="f_P", values=["m_phi", "m_Z"])
          .round(4).to_string(na_rep="—"))
    print("\nSensitivity at log10(tau*)=5.3 across mmsd=0 and mmsd=1.")
    focus53 = variants.loc[variants.target == 5.3]
    print(focus53.pivot(index="method", columns=["f_P", "mmsd"], values="m_phi")
          .round(4).to_string(na_rep="—"))
    at_ref = primary(raw).query("log10_tau_star == 5.5").set_index("f_P")
    if {0.0, 0.5}.issubset(at_ref.index):
        print("\nPacking slope changes at 50% confinement (5.5), independent conditional SE")
        for method in ["lin", "pchip", "1e"]:
            col = "m_phi_" + method
            delta = at_ref.loc[0.5, col] - at_ref.loc[0.0, col]
            err = np.hypot(at_ref.loc[0.5, col + "_se"], at_ref.loc[0.0, col + "_se"])
            print(f"{method}: {delta:+.4f} ± {err:.4f}")
    print(f"\nSaved comparison and sensitivity tables in {Path(args.prefix).parent}")


if __name__ == "__main__":
    main()
