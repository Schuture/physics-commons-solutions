#!/usr/bin/env python3
"""Reproduce §4. Matched stress-controlled Weibull(1,1.5) controls.

Original-seed diagnostic and independent finer-grid stress estimates are kept
separate. Each threshold is a finite-size half-probability crossing. The
straight result integrates over iid thresholds by DP. No 1d_skip data enter.
"""
import os
import argparse
import csv
import json
from pathlib import Path

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_var] = "1"

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit
from exact_two_tip_dp import build_tip_tau_and_slip, cdf_dist, exact_two_tip
from weibull_runs import BASE, GEOMS, ORIGINAL, FINE, design, filename

B = 20_000
BOOT_SEED = 9531
KEYS = ("straight", "row", "full", "in_line", "off_band", "total",
        "in_line_minus_off_band")


def read_samples(folder, L, label, fine):
    """Use the recorded span, with an explicit indicator for the old event cap."""
    n, _, grid = design(L, label, fine)
    path = folder / filename(L, label, fine)
    with path.open() as f:
        data = list(csv.DictReader(f))
    if len(data) != n * len(grid):
        raise ValueError(f"Truncated or unexpected number of trials in {path}")
    blocks = {}
    for k, h in enumerate(grid):
        rows = data[n*k:n*(k+1)]
        for s, r in enumerate(rows):
            assert (int(r["L"]), r["mode"], float(r["beta"]), r["dist"],
                    float(r["p1"]), float(r["p2"]), int(r["w"]), int(r["l0"]),
                    r["ctrl"], r["geom"], float(r["dSigma"]), int(r["sample"])) == (
                        L, "picard", 1., "weibull", 1., 1.5, 1, 16, "stress",
                        GEOMS[label], h/100, s), (path, k, s)
            assert int(r["advance"]) == int(r["lb_final"])-16
            if label != "2dcoh":
                assert int(r["n_offband"]) == 0
        span = np.array([int(r["lb_final"]) >= L//2 for r in rows])
        cap = np.array([int(r["n_total_ev"]) == 80*L for r in rows])
        flags = np.array([int(r["runaway"]) for r in rows])
        assert not (span & cap).any() and np.array_equal(flags, span | cap)
        blocks[h] = dict(span=span, cap=cap,
                         means=[r["x_bulk_mean"] for r in rows],
                         # For a row mask this identifies gaps. For full activity
                         # broken sites outside the strip also enter this ratio.
                         sparse=np.array([float(r["band_width_eff"]) < 1 for r in rows]),
                         advance=np.array([int(r["advance"]) for r in rows]),
                         off=np.array([int(r["n_offband"]) for r in rows]))
    return blocks


def describe(a):
    """Sample probability, binomial plug-in SE and Wilson 95% interval."""
    y = a["span"]
    n = len(y)
    p = float(y.mean())
    z = 1.959963984540054
    t = 1+z*z/n
    c = (p+z*z/(2*n))/t
    w = z*np.sqrt(p*(1-p)/n+z*z/(4*n*n))/t
    arr = a["advance"][~(y | a["cap"])]
    return dict(count=int(y.sum()), p=p, se=np.sqrt(p*(1-p)/n),
                hits_with_fewer_broken_sites_than_span=int((y & a["sparse"]).sum()),
                wilson95=[max(0., c-w), min(1., c+w)], cap=int(a["cap"].sum()),
                n_stopped=len(arr), mean_advance_stopped=float(arr.mean()) if len(arr) else None,
                se_advance_stopped=float(arr.std(ddof=1)/np.sqrt(len(arr))) if len(arr)>1 else None,
                mean_off_count=float(a["off"].mean()))


def paired(before, after):
    """All four joint outcomes are retained. SE = sd(after-before)/sqrt(n)."""
    dif = after.astype(int)-before.astype(int)
    counts = np.bincount(2*before.astype(int)+after.astype(int), minlength=4)
    return dict(counts_00_01_10_11=counts.tolist(), delta=float(dif.mean()),
                se=float(dif.std(ddof=1)/np.sqrt(len(dif))))


def straight_law(L):
    tau, _, _ = build_tip_tau_and_slip(L)
    tau = tau[16:L//2]
    assert np.all(np.diff(tau) > 0)

    def prob(stress):
        p, mass = exact_two_tip(cdf_dist(stress*tau, "weibull", 1., 1.5))
        assert abs(p+mass.sum()-1) < 1e-11
        return p

    d50 = brentq(lambda x: prob(x)-0.5, 0., 2., xtol=1e-12)
    assert abs(prob(d50)-.5) < 1e-10
    return prob, d50


def points(folder, L, fine, prob):
    """Check pairing before using any covariance across geometries."""
    n, seed, grid = design(L, "row", fine)
    row = read_samples(folder, L, "row", fine)
    full = read_samples(folder, L, "2dcoh", fine)
    if not fine:
        tip = read_samples(folder, L, "tip", False)
    out = []
    for h in grid:
        a, b = row[h], full[h]
        assert a["means"] == b["means"], (L, h, "disorder mismatch")
        assert not a["cap"].any()
        rec = dict(dSigma=h/100, p_straight_dp=prob(h/100),
                   row=describe(a), full=describe(b),
                   full_minus_row=paired(a["span"], b["span"]))
        if not fine:
            assert tip[h]["means"] == a["means"]
            assert not (tip[h]["cap"] | b["cap"]).any()
            rec["tip"] = describe(tip[h])
            rec["row_minus_tip"] = paired(tip[h]["span"], a["span"])
        out.append(rec)
    return dict(seed=seed, n_per_stress=n, points=out)


def pava(y):
    """Equal n per stress. Pool adjacent violations in integer success counts."""
    totals, sizes = [], []
    for k in y:
        totals.append(int(k))
        sizes.append(1)
        while len(totals) >= 2 and totals[-2]*sizes[-1] > totals[-1]*sizes[-2]:
            a, b = totals.pop(), sizes.pop()
            totals[-1] += a
            sizes[-1] += b
    return [a/b for a, b in zip(totals, sizes) for _ in range(b)]


def crossing(x, counts, n):
    """Linear inverse after isotonic regression. Center an exact 1/2 plateau."""
    y = pava(counts)
    half = n/2
    if not y[0] <= half <= y[-1]:
        raise ValueError("Half probability is not bracketed")
    j = next(i for i, p in enumerate(y) if p >= half)
    if y[j] == half:
        k = j
        while k+1 < len(y) and y[k+1] == half:
            k += 1
        return (x[j]+x[k])/2
    return x[j-1] + (x[j]-x[j-1])*(half-y[j-1])/(y[j]-y[j-1])


def local_logit(x, y, n, center):
    """Sensitivity check, vectorized grouped-binomial fits on seven points.

    Choose the seven grid points nearest the *original* three-point crossing.
    Column zero of the returned vector is the fit to the data. The rest are
    paired bootstrap replicates. Same fitting window for every replicate.
    """
    idx = np.sort(np.argsort(abs(x-center), kind="stable")[:7])
    x0 = x[idx].mean()
    z = (x[idx]-x0)/.02
    freq = y[:, idx]/n
    a = np.zeros(len(y))
    b = np.zeros(len(y))
    for _ in range(15):
        f = expit(a[:, None] + b[:, None]*z)
        w = f*(1-f)
        r = freq-f
        aa, ab, bb = w.sum(axis=1), w @ z, w @ (z*z)
        ra, rb = r.sum(axis=1), r @ z
        det = aa*bb-ab**2
        da, db = (ra*bb-rb*ab)/det, (rb*aa-ra*ab)/det
        a += da
        b += db
        if max(abs(da).max(), abs(db).max()) < 1e-11:
            break
    else:
        raise ArithmeticError("Local logit did not converge")
    if not np.all(b > 0):
        raise ArithmeticError("Nonpositive slope")
    return x0-.02*a/b, x[idx].tolist()


def estimates(straight, row, full):
    """First entry is the observed estimate, all other entries are replicates."""
    result = {"straight": {"dSigma": straight, "se": 0.0, "method": "two-tip DP root"}}
    inline = straight-row
    off = row-full
    # Compare the two reductions on the same replicate. They share the
    # row estimate with opposite signs and cannot be treated as independent.
    for k, v in zip(KEYS[1:], [row, full, inline, off, straight-full, inline-off]):
        result[k] = dict(dSigma=float(v[0]), se=float(np.std(v[1:], ddof=1)),
                         bootstrap95=np.percentile(v[1:], [2.5, 97.5]).tolist())
    return result


def thresholds(L, original, fine, d50):
    """Resample paired realizations *within* a stress, independently by stress."""
    rng = np.random.default_rng(BOOT_SEED+L)
    rows, n = fine["points"], fine["n_per_stress"]
    x = np.array([r["dSigma"] for r in rows])
    counts = {k: np.empty((B+1, len(x)), dtype=int) for k in ("row", "full")}
    for j, r in enumerate(rows):
        joint = np.array(r["full_minus_row"]["counts_00_01_10_11"])
        res = rng.multinomial(n, joint/n, size=B)
        for k, col in [("row", 2), ("full", 1)]:
            counts[k][0, j] = r[k]["count"]
            counts[k][1:, j] = res[:, col]+res[:, 3]
    linear, logistic, windows = {}, {}, {}
    for k, y in counts.items():
        linear[k] = np.array([crossing(x, v, n) for v in y])
        center = crossing([r["dSigma"] for r in original["points"]],
                          [r[k]["count"] for r in original["points"]],
                          original["n_per_stress"])
        logistic[k], windows[k] = local_logit(x, y, n, center)
    # Treating every cap as a success gives the other endpoint of the
    # event-limit sensitivity check, with probability shifted upward.
    upper = counts["full"][0]+np.array([r["full"]["cap"] for r in rows])
    cap_change = crossing(x, upper, n)-linear["full"][0]
    return dict(primary=estimates(d50, **linear),
                sensitivity_local_logit=estimates(d50, **logistic),
                local_logit_grid=windows, bootstrap_seed=BOOT_SEED+L,
                capped_full=int(sum(r["full"]["cap"] for r in rows)),
                shift_if_caps_count_as_full_runaway=float(cap_change))


def analyze_size(folder, L):
    prob, d50 = straight_law(L)
    original = points(folder, L, False, prob)
    fine = points(folder, L, True, prob)
    th = thresholds(L, original, fine, d50)
    print(f"L={L}  original at 0.55  tip/row/full: " +
          "/".join(str(original["points"][1][k]["count"]) for k in ("tip","row","full")))
    for kind in ["primary", "sensitivity_local_logit"]:
        print(f"  {kind} " + "  ".join(
            f"{k} {v['dSigma']:.6f} +/- {v['se']:.6f}" for k, v in th[kind].items()))
    print(f"  caps: {th['capped_full']}   D50 sensitivity: {th['shift_if_caps_count_as_full_runaway']:.6g}")
    return dict(original=original, fine=fine, thresholds=th)


def main():
    if not __debug__:
        raise RuntimeError("Run without Python -O to keep the data checks enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", type=Path, default=BASE)
    parser.add_argument("--size", type=int, choices=tuple(FINE),
                        help="diagnostics only, do not overwrite summary")
    args = parser.parse_args()
    folder = args.base / "data"
    if args.size:
        analyze_size(folder, args.size)
        return
    result = dict(
        model="expB, Picard beta=1, stress, Weibull mean=1 shape=1.5, w=1, l0=16",
        event="span >= L/2 inside abs(y-y0)<=2 before 80L completed updates",
        method="Straight DP root. Row and full: linear inverse of isotonic probabilities at 1/2 on an independent grid.",
        differences=("in_line = straight - row; off_band = row - full; total = straight - full; "
                     "in_line_minus_off_band = straight - 2*row + full"),
        sampling="Resample paired row/full outcomes within each size and stress. SD and percentile limits.",
        bootstrap_replicates=B, sizes={str(L): analyze_size(folder, L) for L in ORIGINAL})
    (args.base / "weibull_summary.json").write_text(
        json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
