#!/usr/bin/env python3
"""XY check at the temperature in Dillon et al., Fig. 6.

Read window counts from xy_data/*.umb and xy_data/*.ublk. Report the
reweighted 90%-10% change in high-density weight as well as the barrier.
This file only analyzes the new runs. It does not modify the original data.
"""
import argparse
import csv
import io
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit, logsumexp

from analyze_umbrella_ext import extract_obs, load_umb, solve_wham

HERE = Path(__file__).resolve().parent
TABLE = HERE / "xy_barriers.csv"


def chain_wham(counts, wins, n, beta, mu_ref):
    """Solve WHAM for this chain of overlapping windows, with no triple overlap.

    Let H(n) be total counts and M_i be the total from window i. If f_i is
    minus its log normalization, the fraction of H assigned to window i by
    WHAM is proportional to w_i = M_i exp(f_i + beta*(mu_i-mu_ref)*n)
    on its support. The fitted counts for window i must sum to M_i. Summing
    this requirement from the left up to window i leaves only the overlap
    with i+1 undetermined. Fit the right window's share of those counts by
    a single monotonic root for f_{i+1}-f_i. Repeating solves all equations
    up to an additive constant. Check the full normalization residual below.
    """
    M = counts.sum(axis=1)
    H = counts.sum(axis=0)
    if np.any(M <= 0):
        raise ValueError("Empty window")
    support = np.array([(n >= w["lo"]) & (n <= w["hi"]) for w in wins])
    if np.any(counts[~support] != 0) or np.any(support.sum(axis=0) > 2):
        raise ValueError("Inconsistent counts or triple overlap")
    if any(wins[i]["hi"] >= wins[i+2]["lo"] for i in range(len(wins)-2)):
        raise ValueError("Window order does not form a chain")
    log_bias = np.array([np.where(ok, beta*(w["mu"]-mu_ref)*n, -np.inf)
                         for w, ok in zip(wins, support)])
    base = log_bias + np.log(M)[:, None]
    f = np.zeros(len(wins))
    overlaps = []
    for i in range(len(wins)-1):
        common = support[i] & support[i+1]
        left, right = counts[i:i+2, common].sum(axis=1)
        if min(left, right) <= 0:
            raise ValueError("Disconnected windows")
        overlaps.append(min(left, right))
        offset = base[i+1, common] - base[i, common]

        def score(df):
            return H[common] @ expit(offset + df) - right

        delta = brentq(score, -max(offset)-60, -min(offset)+60, xtol=1e-13)
        f[i+1] = f[i] + delta

    valid = H > 0
    log_z = np.full(len(n), -np.inf)
    log_z[valid] = np.log(H[valid]) - logsumexp(base[:, valid] + f[:, None], axis=0)
    res = np.max(np.abs(f + logsumexp(log_z[None, :] + log_bias, axis=1)))
    if not res < 1e-9:
        raise ArithmeticError(f"WHAM equation residual {res}")
    log_z -= np.max(log_z)
    return log_z, int(min(overlaps)), float(res)


def profile(log_z, n, N, beta, mu_ref):
    """Original estimator, then reweight at fixed density cut for phase weights."""
    o = extract_obs(log_z, n, N, beta, mu_ref)
    if not o["dF"] > 0:
        raise ValueError("No resolved peaks")
    cut = round(o["rho_min"] * N)

    def prob(D):
        log_p = log_z - beta*(D + mu_ref)*n
        p = np.exp(log_p - log_p.max())
        return p/p.sum()

    def boundary(target):
        return brentq(lambda D: prob(D)[n >= cut].sum() - target,
                      -o["mu_eq"]-0.03, -o["mu_eq"]+0.03, xtol=1e-13)

    D90, D10 = boundary(0.9), boundary(0.1)
    between = (n >= round(o["rho_lo"]*N)) & (n <= round(o["rho_hi"]*N))
    sampled = np.isfinite(log_z)
    return dict(D_eq=-o["mu_eq"], dF=o["dF"], dF_ew=o["dF_ew"],
                dF_s004=o["dF_smooth"]["0.004"], dF_s012=o["dF_smooth"]["0.012"],
                rho_lo=o["rho_lo"], rho_min=o["rho_min"], rho_hi=o["rho_hi"],
                chi_max=o["chi_max"], D90=D90, D10=D10, width=D10-D90,
                V110=1-prob(1.10) @ n/N, V118=1-prob(1.18) @ n/N,
                V120=1-prob(1.20) @ n/N, low_tail=o["tail_lo"], gaps=o["int_gaps"],
                n_first=int(n[sampled].min()), n_last=int(n[sampled].max()),
                missing_between=int((between & ~sampled).sum()))


def analyze(prefix, audit=False):
    header, wins, C, blocks, _ = load_umb(str(prefix))
    T = header["T"]
    L = header["L"]
    N = L*L
    n = np.arange(header["nmin"], header["nmax"]+1, dtype=float)
    mu_ref = header["mu_ref"]
    W = header["W"]
    B = len(blocks)
    assert header["p"] == 0 and len(wins) == W and W == len(C)
    assert np.all(blocks.sum(axis=2) == header["n_meas"]/B)
    # Verify agreement of the two independent file representations of counts.
    check = np.zeros_like(C)
    with open(str(prefix) + ".umb") as src:
        for line in src:
            if not line.startswith(("#", "WIN", "DATA")):
                i, ni, count = map(int, line.split()[:3])
                check[i, ni-header["nmin"]] += count
    np.testing.assert_array_equal(C, check)
    residuals = []

    def estimate(hist, full=False):
        log_z, overlap, res = chain_wham(hist, wins, n, 1/T, mu_ref)
        residuals.append(res)
        if full and audit:
            ref, _, error, _ = solve_wham(hist, wins, n, 1/T, mu_ref,
                                          max_iter=20000, tol=1e-11)
            valid = np.isfinite(log_z)
            assert error < 1e-11 and np.array_equal(valid, np.isfinite(ref))
            deviation = np.max(np.abs(log_z[valid] - ref[valid]))
            print(f"{prefix.name}  max |log Z iterative - chain| = {deviation:.2e}")
            if deviation > 1e-7:
                raise ArithmeticError("WHAM solvers disagree")
        if full and overlap < 500:
            raise ValueError(f"{prefix.name}: ov_min={overlap} < 500")
        return dict(profile(log_z, n, N, 1/T, mu_ref), ov_min=overlap)

    stats = estimate(C, full=True)
    # Pair contiguous blocks to check the effect of a longer deletion interval.
    for groups, suffix in [(B, "_se"), (B//2, "_se5")]:
        jack = [estimate(C-chunk.sum(axis=0)) for chunk in np.split(blocks, groups)]
        names = ("D_eq", "dF", "dF_ew", "chi_max", "width", "V110", "V118", "V120")
        for name in names if groups == B else ("D_eq", "dF"):
            vals = np.array([j[name] for j in jack])
            stats[name+suffix] = math.sqrt((groups-1)/groups * ((vals - vals.mean())**2).sum())
    for half, hist in enumerate(np.split(blocks, 2), 1):
        stats[f"dF_half{half}"] = estimate(hist.sum(axis=0))["dF"]
    return dict(run=prefix.name, T=T, L=L, seed=header["seed"], **stats,
                max_WHAM_residual=max(residuals))


def render(rows):
    buf = io.StringIO()
    keys = list(rows[0])
    w = csv.DictWriter(buf, fieldnames=keys, lineterminator="\n")
    w.writeheader()
    for r in rows:
        w.writerow({k: f"{v:.10g}" if isinstance(v, float) else v for k, v in r.items()})
    return buf.getvalue()


def verify(rows):
    with TABLE.open() as src:
        saved = list(csv.DictReader(src))
    if len(rows) != len(saved):
        raise ValueError("Run count differs from the saved table.")
    for actual, expected in zip(rows, saved):
        if actual["run"] != expected["run"] or set(actual) != set(expected):
            raise ValueError("Unexpected run or fields.")
        for name, value in actual.items():
            if name == "run":
                continue
            if not math.isclose(value, float(expected[name]), rel_tol=1e-7, abs_tol=1e-9):
                raise ValueError(f"{actual['run']} {name}: {value} != {expected[name]}")


def print_diagnostics(rows):
    """Print the diagnostics used to assess the two-seed comparison."""
    print("Diagnostic ranges across these runs:")
    for label, numbers in [
        ("minimum overlap", [r["ov_min"] for r in rows]),
        ("empty bins between peaks", [r["missing_between"] for r in rows]),
        ("low-tail mass", [r["low_tail"] for r in rows]),
        ("absolute change in dF at equal weights", [abs(r["dF_ew"]-r["dF"]) for r in rows]),
        ("absolute change in dF with smoothing", [abs(r[k]-r["dF"]) for r in rows
                                                  for k in ("dF_s004", "dF_s012")]),
        ("absolute difference in dF between halves",
         [abs(r["dF_half2"]-r["dF_half1"]) for r in rows]),
        ("dF SE with ten blocks", [r["dF_se"] for r in rows]),
        ("dF SE with five blocks", [r["dF_se5"] for r in rows]),
        ("maximum WHAM residual", [r["max_WHAM_residual"] for r in rows]),
    ]:
        print(f"  {label}: {min(numbers):.5g} to {max(numbers):.5g}")
    print("Fig. 6 comparison (T=0.420, L=16):")
    for r in rows:
        if r["T"] == 0.420 and r["L"] == 16:
            print("  {run}: V(1.10)={V110:.6f}, V(1.20)={V120:.6f}, "
                  "D90={D90:.6f}, D10={D10:.6f}".format(**r))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", type=Path, default=HERE / "xy_data")
    ap.add_argument("--audit", action="store_true", help="also solve full-sample WHAM by iteration")
    ap.add_argument("--write", action="store_true", help="replace xy_barriers.csv")
    args = ap.parse_args()
    rows = []
    for path in sorted(args.data.glob("xy*.umb")):
        r = analyze(path.with_suffix(""), args.audit)
        rows.append(r)
        print(f"{r['run']}  D_eq={r['D_eq']:.6f} +/- {r['D_eq_se']:.6f}  "
              f"dF={r['dF']:.3f} +/- {r['dF_se']:.3f}  "
              f"halves {r['dF_half1']:.2f} / {r['dF_half2']:.2f}  "
              f"width={r['width']:.6f}  min overlap={r['ov_min']}  gaps={r['gaps']}  "
              f"missing between peaks={r['missing_between']}", flush=True)
    if not rows:
        raise ValueError("No XY histograms")
    print_diagnostics(rows)
    if args.write:
        TABLE.write_text(render(rows))
    else:
        verify(rows)
        print("XY histogram checks passed.")


if __name__ == "__main__":
    main()
