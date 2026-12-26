#!/usr/bin/env python3
"""Recompute the review tables from the posted run summaries (standard library).

Usage: python3 refit.py [--write]
Without --write, verify the printed and archived fits and the supplied CSV.
The data source for fitting is mc_runs, never the previously fitted numbers.
"""
import argparse
import csv
import io
import json
import math
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
CSV = HERE / "finite_size_fits.csv"
MIN_OVERLAP = 500


def mean(x, w):
    return math.fsum(a * b for a, b in zip(x, w)) / math.fsum(w)


def fit(x, y, sigma, fixed=None):
    """WLS of y = a + b*x. Treat the supplied independent SEs as absolute."""
    if not len(x) == len(y) == len(sigma) or min(sigma) <= 0:
        raise ValueError("Check inputs and error bars.")
    w = [1 / e**2 for e in sigma]
    x0 = mean(x, w)
    y0 = mean(y, w)
    if fixed is None:
        xx = math.fsum(k * (v - x0)**2 for k, v in zip(w, x))
        xy = math.fsum(k * (v - x0) * (u - y0) for k, v, u in zip(w, x, y))
        b = xy / xx
        se_b = math.sqrt(1 / xx)
        se_a = math.sqrt(1 / math.fsum(w) + x0**2 / xx)
        dof = len(x) - 2
    else:
        b = fixed
        se_b = None
        se_a = math.sqrt(1 / math.fsum(w))
        dof = len(x) - 1
    a = y0 - b*x0
    chi2 = math.fsum(((u - a - b*v) / e)**2 for v, u, e in zip(x, y, sigma))
    if dof == 0:
        # Two distinct points interpolate exactly. Omit roundoff noise.
        assert chi2 < 1e-16
        chi2 = 0.0
    return dict(intercept=a, se_intercept=se_a, slope=b, se_slope=se_b,
                chi2=chi2, dof=dof, reduced_chi2=chi2/dof if dof > 0 else None)


def trend_with_log(rows):
    """Allow both L and ln L to vary. Solve the centered 2x2 slope system."""
    L = [r["L"] for r in rows]
    logL = [math.log(ell) for ell in L]
    F = [r["dF"] for r in rows]
    w = [1/r["dF_err"]**2 for r in rows]

    def inner(x, y):
        x0, y0 = mean(x, w), mean(y, w)
        return math.fsum(k*(xi-x0)*(yi-y0) for k, xi, yi in zip(w, x, y))

    a, b, c = inner(L, L), inner(L, logL), inner(logL, logL)
    det = a*c - b*b
    if det <= 0 or len(set(L)) < 3:
        raise ValueError("At least three distinct sizes needed")
    u, v = inner(L, F), inner(logL, F)
    s, q = (c*u-b*v)/det, (a*v-b*u)/det
    intercept = mean(F, w) - s*mean(L, w) - q*mean(logL, w)
    chi2 = math.fsum(k*(fi-intercept-s*li-q*zi)**2
                     for k, fi, li, zi in zip(w, F, L, logL))
    return dict(intercept=intercept, s=s, se_s=math.sqrt(c/det),
                q=q, se_q=math.sqrt(a/det), corr=-b/math.sqrt(a*c),
                chi2=chi2, dof=len(rows)-3)


def fits(rows):
    size = [r["L"] for r in rows]
    x = [math.log(L) for L in size]
    y = [r["dF"] for r in rows]
    # Same floor as in the posted aggregation. Inactive for every barrier
    # quoted in the text. It matters only for some near-zero barriers.
    e = [max(0.05, r["dF_err"]) for r in rows]
    z = [math.log(r["chi_max"]) for r in rows]
    ez = [r["chi_max_err"]/r["chi_max"] for r in rows]
    result = dict(linear=fit(size, y, e), log=fit(x, y, e),
                  constant=fit(size, y, e, 0), power=fit(x, z, ez))
    for exponent in (1.52, 1.76, 2.0):
        result[f"power_{exponent:.2f}"] = fit(x, z, ez, exponent)
    return result


def group_runs(data):
    groups = defaultdict(list)
    for label, row in data["mc_runs"].items():
        if row["ov_min"] >= MIN_OVERLAP:
            groups[row["p"], row["T"]].append(dict(row, name=label))
    return {key: sorted(rows, key=lambda r: (r["L"], r["name"]))
            for key, rows in sorted(groups.items()) if len({r["L"] for r in rows}) >= 2}


def check_archive(groups, data):
    """Cross-check all-size slopes and errors, not just the 0.455 example."""
    eligible = {name for name, r in data["mc_runs"].items() if r["ov_min"] >= MIN_OVERLAP}
    fitted = {r["name"] for rows in groups.values() for r in rows}
    print(f"Archived runs: {len(data['mc_runs'])}, satisfying overlap cut: {len(eligible)}, "
          f"in multi-size fits: {len(fitted)}, tensor flows: {len(data['tnr_bisections'])}")
    print("Single-size runs above cut:", ", ".join(sorted(eligible - fitted)))
    assert len(groups) == len(data["fits"]) == 20
    for (p, T), rows in groups.items():
        old = data["fits"][f"p{p}_T{T:.5f}"]
        assert [r["L"] for r in rows] == old["Ls"]
        f = fits(rows)
        pairs = [(f["linear"]["slope"], "dF_2bsig"),
                 (f["linear"]["se_slope"], "dF_2bsig_err"),
                 (f["linear"]["intercept"], "dF_a"),
                 (f["linear"]["se_intercept"], "dF_a_err"),
                 (f["power"]["slope"], "alpha_all"),
                 (f["power"]["se_slope"], "alpha_all_err")]
        if len(rows) > 2:
            pairs += [(f["linear"]["reduced_chi2"], "chi2_dof_dF"),
                      (f["power"]["reduced_chi2"], "chi2_dof_chi")]
        tail = [r for r in rows if r["L"] >= 32]
        if len(tail) >= 3:
            tail_fit = fits(tail)["power"]
            pairs.extend([(tail_fit["slope"], "alpha_ge32"),
                          (tail_fit["se_slope"], "alpha_ge32_err")])
        if old.get("chi_m_slope") is not None:
            mag = fit([math.log(r["L"]) for r in rows],
                      [math.log(r["chi_m_eq"]) for r in rows], [1.0]*len(rows))
            pairs.append((mag["slope"], "chi_m_slope"))
        for value, key in pairs:
            if not math.isclose(value, old[key], rel_tol=1e-8, abs_tol=1e-9):
                raise ValueError(f"Disagreement for p={p}, T={T}, {key}: {value} vs {old[key]}")
    print("Checked all 20 archived groups against mc_runs (defined fit statistics only).")


def table_csv(groups):
    buf = io.StringIO()
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(["p", "T", "Lmin", "n", "runs", "model", "intercept", "se_intercept",
                     "slope", "se_slope", "chi2", "dof", "reduced_chi2"])
    for (p, T), rows in groups.items():
        for cutoff in sorted({r["L"] for r in rows})[:-1]:
            keep = [r for r in rows if r["L"] >= cutoff]
            for kind, res in fits(keep).items():
                writer.writerow([p, f"{T:.5f}", cutoff, len(keep),
                                 " ".join(r["name"] for r in keep), kind] +
                                [f"{x:.10g}" if isinstance(x, float) else x for x in res.values()])
    return buf.getvalue()


def check_csv(recomputed):
    """Allow numerical roundoff across standard-library math implementations."""
    with CSV.open() as fp:
        saved = list(csv.DictReader(fp))
    rows = list(csv.DictReader(io.StringIO(recomputed)))
    if len(rows) != len(saved):
        raise ValueError("Wrong number of rows in the supplied CSV")
    for computed, archived in zip(rows, saved):
        if computed.keys() != archived.keys():
            raise ValueError("Different CSV headers")
        for col, val in computed.items():
            if val == archived[col]:
                continue
            if col in ("runs", "model") or not val or not archived[col] or not math.isclose(
                    float(val), float(archived[col]), rel_tol=2e-9, abs_tol=1e-10):
                raise ValueError(f"Recomputed {col} for {computed['runs']} differs from the supplied CSV")


def print_review(groups, data):
    print("\np=8, T=0.455. Free intercepts, absolute errors, raw chi-square.")
    print("min  n dof        a(SE)               b(SE)         X2_L        c(SE)             d(SE)       X2_log  X2_const")
    rows = groups[8, 0.455]
    for i, row in enumerate(rows[:-1]):
        d = fits(rows[i:])
        print(f"{row['L']:3} {len(rows)-i:2} {d['linear']['dof']:3}", end="")
        for key in ("linear", "log"):
            u = d[key]
            print(f"  {u['intercept']:8.5f}({u['se_intercept']:.5f})"
                  f" {u['slope']:+.5f}({u['se_slope']:.5f}) {u['chi2']:8.4f}", end="")
        print(f"  {d['constant']['chi2']:8.4f}")
    print("Constant model has n-1 degrees of freedom. Last two-point lines interpolate.")
    print("Allowing both terms (intercept + s L + q ln L), all six sizes:")
    combined = trend_with_log(rows)
    print("  " + "  ".join(f"{k}={v:.8g}" for k, v in combined.items()))
    print("\nAll-size slopes. Last columns fix the log-log susceptibility slope and fit its intercept.")
    print(" p    T        L                       s_L(SE)         alpha(SE)      X2_(1.52,1.76,2.00)")
    for (p, T), rows in groups.items():
        d = fits(rows)
        if len(rows) < 3:
            continue
        print(f"{p:2d}  {T:.4f}  {','.join(str(r['L']) for r in rows):22s}"
              f" {d['linear']['slope']:+.5f}({d['linear']['se_slope']:.5f})  "
              f"{d['power']['slope']:.4f}({d['power']['se_slope']:.4f})    "
              + " ".join(f"{d[k]['chi2']:7.2f}" for k in ("power_1.52", "power_1.76", "power_2.00")))
    print("\nNominal historical ranges, with no probabilistic interpretation:")
    for label, x, ex, y, ey in [
            ("p=8 T", 0.460, 0.004, 0.4545, 0.003),
            ("p=8 mu", -1.103, 0.008, -1.1137, 0.005),
            ("XY T", 0.459, 0.004, 0.40, 0.02), ("XY D", 1.102, 0.008, 1.15, 0.05)]:
        low, high = max(x-ex, y-ey), min(x+ex, y+ey)
        region = f"[{low:.4f}, {high:.4f}]" if low <= high else "disjoint"
        print(f"{label}: [{x-ex:.4f}, {x+ex:.4f}], [{y-ey:.4f}, {y+ey:.4f}], "
              f"difference={x-y:+.4f}, overlap={region}")
    print("\nSensitivity at p=8, T=0.455. Nominal dF errors reused only as weights.")
    gapless = [r for r in groups[8, 0.455] if r["int_gaps"] == 0]
    print("Excluding any run with gaps leaves", [r["L"] for r in gapless],
          "linear:", fits(gapless)["linear"])
    for label in ("dF_ew", "half_1", "half_2"):
        alt = [dict(r, dF=(r[label] if label == "dF_ew" else
                           float(r["h1_h2_dF"].split("/")[int(label[-1])-1])))
               for r in groups[8, 0.455]]
        print(label, "Lmin=16,24,32,48:",
              " ".join(f"{fits(alt[i:])['linear']['slope']:+.5f}" for i in range(4)))
    print("\nMatched sizes L=24,32,48 for the cross-model comparison:")
    for tag in [(6, 0.505), (7, 0.470), (8, 0.455), (8, 0.460), (0, 0.455), (0, 0.460)]:
        subset = [r for r in groups[tag] if r["L"] in (24, 32, 48)]
        assert len(subset) == 3
        d = fits(subset)
        print(tag, "linear slope, power exponent (1 dof each):", *(
            f"{d[key]['slope']:.5f} +/- {d[key]['se_slope']:.5f}, chi2 {d[key]['chi2']:.4f}"
            for key in ("linear", "power")))
        print(f"  mu_eq(48)={subset[-1]['mu_eq']:.5f}, fixed-power chi2 (2 dof each): "
              f"1.52 -> {d['power_1.52']['chi2']:.5f}, 1.76 -> {d['power_1.76']['chi2']:.5f}")
    print("\nStored low-bracket tensor flows. Gap 0 is the second eigenvalue in the even singlet sector.")
    print(f"{'tag':18s} {'L':>4} {'mu_mid':>12} {'gap_0':>9} {'gap_1':>9} {'gap_2':>9} {'c_eff':>9} {'invariant':>10}")
    for name, r in data["tnr_bisections"].items():
        if r["T"] not in (0.455, 0.46):
            continue
        for h in r["h_lo"]:
            q = h["q_low"]
            gaps = [q["0,1"][1], q["1,1"][0], q["2,1"][0]]
            print(f"{name:18s} {h['L']:4} {r['mu_c']:12.8f}", *(f"{g:9.5f}" for g in gaps),
                  f"{h['c']:9.5f} {h['chi_inv']:10.5f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate finite_size_fits.csv")
    args = parser.parse_args()
    data = json.loads((HERE / "summary_results.json").read_text())
    groups = group_runs(data)
    check_archive(groups, data)
    out = table_csv(groups)
    if args.write:
        CSV.write_text(out)
    else:
        check_csv(out)
    print_review(groups, data)


if __name__ == "__main__":
    main()
