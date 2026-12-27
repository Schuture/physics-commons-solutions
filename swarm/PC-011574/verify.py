#!/usr/bin/env python3
"""Independent checks against the input rows. No import from analyze or archive."""

import argparse
import csv
import gzip
import json
import os
from math import log, fsum, sqrt, pi, erfc, isclose, isfinite
from pathlib import Path

# Keep refitting single-threaded, including BLAS operations.
os.environ.update(
    OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", BLIS_NUM_THREADS="1"
)
import numpy as np

ROOT = Path(__file__).resolve().parent
WINS = [(2, 5), (1.5, 5.5), (2, 6), (2, 7), (3, 8), (4, 10), (5, 10)]
TARGET = {"m2": 4.0, "m3": 11.0 / 3.0, "minf": 3.0}


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def equal(x, y, key, tol=2.0e-9):
    check(isclose(x, y, rel_tol=tol, abs_tol=tol), f"{key}: {x!r} != {y!r}")


def json_file(path):
    def invalid(k):
        raise ValueError("invalid JSON token " + k)

    return json.loads(path.read_text(), parse_constant=invalid)


def read(path):
    with gzip.open(path, "rt") as f:
        return list(csv.DictReader(f))


def units(K, G, rho):
    inv_cubed = ((rho / (K + 4 * G / 3)) ** 1.5 + 2 * (rho / G) ** 1.5) / 3
    return (6 * pi * pi * rho / inv_cubed) ** (1 / 3)


def estimator(u, lo, hi):
    """Score in unshifted log(u); likelihood uses the direct endpoint powers."""
    vals = sorted(x for x in u if lo <= x <= hi)
    n = len(vals)
    if n < 20:
        return n, None, None, None
    mean = fsum(map(log, vals)) / n

    def expected(s):
        exponent = s + 1
        a, b = lo**exponent, hi**exponent
        return (b * log(hi) - a * log(lo)) / (b - a) - 1 / exponent

    left, right = -0.99, 15.0  # Keep direct stress endpoint powers representable.
    check(expected(left) < mean < expected(right), "fit outside verifier bracket")
    for _ in range(60):
        middle = (left + right) / 2
        if expected(middle) < mean:
            left = middle
        else:
            right = middle
    s = (left + right) / 2

    def loglik(t):
        return n * (t * mean - log((hi ** (t + 1) - lo ** (t + 1)) / (t + 1)))

    a, b = lo ** (s + 1), hi ** (s + 1)
    ks = 0.0
    for j, x in enumerate(vals):
        cdf = (x ** (s + 1) - a) / (b - a)
        ks = max(ks, (j + 1) / n - cdf, cdf - j / n)
    return n, s, ks, loglik


def compare_fit(out, u, lo, hi, label, target):
    n, s, ks, ll = estimator(u, lo, hi)
    check(n == out["n_eps1"], label + " count")
    if s is None:
        check(out["s_eps1"] is None, label + " sparse fit")
        return
    equal(s, out["s_eps1"], label + " slope")
    equal(ks, out["ks"], label + " KS")
    for key, null in [("3", 3), ("4", 4), ("ghet", target)]:
        stat = 2 * (ll(s) - ll(null))
        equal(stat, out[f"LR_vs_{key}"], label + " LR")
        p = erfc(sqrt(max(0.0, stat) / 2))
        # Tiny probabilities are compared relatively.
        check(isclose(p, out[f"p_vs_{key}"], rel_tol=3.0e-8, abs_tol=1.0e-300), label + " p-value")


def verify_bootstrap(strata, row, lo, hi, draws):
    """Independent direct clustered resampling and Newton scoring for the main fits."""
    num = np.zeros(draws)
    total = np.zeros(draws)
    for meta, groups in strata:
        p = meta["n_parents"]
        rng = np.random.default_rng(np.random.SeedSequence([11574, meta["seed"]]))
        weights = rng.multinomial(p, np.full(p, 1.0 / p), size=draws)
        for j, group in enumerate(groups):
            logs = [log(u / hi) for u in group if lo <= u <= hi]
            num += weights[:, j] * len(logs)
            total += weights[:, j] * fsum(logs)
    check(num.min() >= 20, "insufficient modes in bootstrap verification")
    y = total / num
    r = np.full(draws, 4.5)
    length = log(hi / lo)
    for _ in range(12):
        c = np.exp(-length * r)
        grad = length * c / (1 - c) - 1 / r - y
        hessian = 1 / (r * r) - length**2 * c / (1 - c) ** 2
        r -= grad / hessian
    equal(float(np.std(r, ddof=1)), row["se_eps1"], "bootstrap SE")
    for x, v in zip(np.quantile(r - 1, [0.025, 0.975]), row["ci95"]):
        equal(x, v, "bootstrap percentile")


def check_pressure_response(file, samples):
    """Reconstruct the relaxed volume derivative from the two pressure readings."""
    with file.open() as f:
        rows = list(csv.DictReader(f))
    steps = [1e-4, 5e-5, 2.5e-5]
    cases = ["N256_m2_T01", "N256_m3_T01", "N256_minf_T01", "N256_minf_rho13"]
    check(
        [(r["prefix"], float(r["h"])) for r in rows] == [(c, h) for c in cases for h in steps],
        "pressure test coverage",
    )
    errors = {h: [] for h in steps}
    for r in rows:
        prefix = r.pop("prefix")
        v = {key: float(x) for key, x in r.items()}
        check(v["pid"] == v["qid"] == 0, "pressure test sample")
        sample = samples[prefix]
        for col, key in [("p0", "p"), ("K_born", "K_born"), ("K", "K")]:
            equal(v[col], float(sample[key]), prefix + " reference " + col)
        check(max(v["fnorm_minus"], v["fnorm_plus"]) < 1e-9, prefix + " strained state")
        equal((v["K_old"] + 8 * v["K_born"]) / 9, v["K"], "nonaffine factor")
        fd = (v["p_minus"] - v["p_plus"]) / (2 * v["h"])
        equal(fd, v["K_fd"], prefix + " derivative")
        err = abs(fd / v["K"] - 1)
        equal(err, v["relative_error"], prefix + " derivative error")
        check(abs(fd - v["K_old"]) > abs(fd - v["K"]), prefix + " K correction")
        errors[v["h"]].append(err)
    print("Pressure response, maximum relative errors over four structures")
    for h, group in errors.items():
        print(f"h={h:.2g} max error={max(group):.6g}")


def check_spectrum_diagnostics(data, by_name, failures, pilot):
    with (data / "rejected_dense.csv").open() as f:
        rows = list(csv.DictReader(f))
    check(len(rows) == len(failures) == 3, "dense check inventory")
    for row in rows:
        key = ("N256_minf_T01", int(row["pid"]), int(row["qid"]))
        failed = failures.pop(key)
        lam = [float(row["lambda" + str(i)]) for i in range(1, 7)]
        check(lam == sorted(lam) and lam[0] < -1e-9 and abs(lam[3]) < 1e-10, "dense negatives")
        equal(lam[0], float(failed["lam_min"]), "negative eigenvalue", 2e-12)
        equal(float(row["fnorm"]), float(failed["fnorm"]), "failed force norm", 1e-17)
    for N, k in [(256, 10), (1024, 16)]:
        name = f"N{N}_m3_T01"
        q = by_name[name]["quenches"]
        rows = read(data / f"pilot_{N}.csv.gz")
        ref = [
            m for m in read(data / f"{name}_modes.csv.gz") if int(m["pid"]) == 0 and int(m["k"]) < k
        ]
        check(len(rows) == len(ref) == k * q == pilot[str(N)]["n"], "pilot coverage")
        for x, y in zip(rows, ref):
            check((x["qid"], x["k"]) == (y["qid"], y["k"]), "pilot index")
        for field in ["omega", "pr"]:
            for x, y in zip(rows, ref):
                equal(float(x[field + "_ref"]), float(y[field]), "pilot reference")
            error = max(abs(float(x[field + "_ref"]) - float(x[field + "_test"])) for x in rows)
            equal(error, pilot[str(N)]["max_abs_delta_" + field], "pilot error")
            check(error < 1e-6, "excessive pilot discrepancy")
        print(f"N={N} pilot: {len(ref)} (omega, PR) pairs checked")
    print("Dense eigenvalues confirmed for all three force failures")


def verify_stress(path, record, keep):
    """Check stress counts independently against first-quench coordination."""
    N = record["N"]
    levels = {"pair": [], "particle": []}
    pairs = {int(x["pid"]): round(float(x["Z"]) * N / 2) for x in keep if int(x["qid"]) == 0}
    particles = {pid: N for pid in pairs}
    inventory = {"pair": pairs, "particle": particles}
    with gzip.open(path, "rt") as f:
        rows = csv.reader(f)
        check(next(rows) == ["pid", "level", "abs_sxy"], "stress columns")
        for pid, level, s in rows:
            inventory[level][int(pid)] -= 1
            levels[level].append(float(s) / record["G"])
    check(not any(pairs.values()) and not any(particles.values()), str(path) + " stress inventory")
    for label, key, lo, hi in [("pair", "pair", 1e-10, 1e-7), ("particle", "part", 1e-6, 1e-4)]:
        n, s, _, _ = estimator(levels[label], lo, hi)
        check(n == record["n_" + key + "_stress_fit"], label + " stress interval count")
        equal(-s, record["alpha_" + key], label + " stress exponent")


def verify(root, data, path):
    manifest = json_file(root / "manifest.json")
    summary = json_file(path)
    reference = json_file(root / "original_fits.json")
    by_name = {r["prefix"]: r for r in summary["runs"]}
    check(len(by_name) == len(manifest), "manifest size")
    pools = {pot: [] for pot in TARGET}
    nrows, keep_total, attempted, min_coverage = 0, 0, 0, float("inf")
    max_modulus_error = 0.0
    max_s_error = 0.0
    recovered = 0
    n_archived = 0
    samples, failures = {}, {}
    for meta in manifest:
        name = meta["prefix"]
        r = by_name[name]
        historical = reference["runs"][name]
        N, P, Q = (meta[k] for k in ("N", "n_parents", "quenches"))
        ids = {(pid, qid) for pid in range(P) for qid in range(Q)}
        h = read(data / f"{name}_is.csv.gz")

        def key(x):
            return int(x["pid"]), int(x["qid"])

        check(
            len(h) == len(ids) and {key(x) for x in h} == ids, name + " incomplete quench inventory"
        )
        keep = [x for x in h if float(x["fnorm"]) < 1.0e-9 and float(x["lam_min"]) >= -1.0e-9]
        check(
            all(
                (int(x["conv"]) == 1) == (float(x["fnorm"]) < 1.0e-9)
                and (int(x["saddle"]) == 1) == (float(x["lam_min"]) < -1.0e-9)
                for x in h
            ),
            name + " flags",
        )
        check(len(keep) == r["n_is_kept"], name + " structures")
        valid = {key(x) for x in keep}
        samples[name] = next(x for x in keep if key(x) == (0, 0))
        failures.update({(name, *key(x)): x for x in h if key(x) not in valid})
        attempted += len(h)
        keep_total += len(keep)

        def mean(col):
            return fsum(float(x[col]) for x in keep) / len(keep)

        p, G, K, KB = (mean(k) for k in ("p", "G", "K", "K_born"))
        D = units(K, G, meta["rho"])
        for v, c in [(p, "p"), (K, "K"), (G, "G"), (KB, "K_born"), (p / K, "p_over_K"), (D, "wD")]:
            equal(v, r[c], name + " " + c)
        old_D = units(historical["K_before_correction"], historical["G"], meta["rho"])
        equal(old_D, historical["wD"], name + " historical units")
        residual = abs(K - (8.0 * KB + historical["K_before_correction"]) / 9.0)
        if residual < 1e-7 and abs(p - historical["p"]) < 1e-7 and abs(G - historical["G"]) < 1e-7:
            n_archived += 1
        max_modulus_error = max(max_modulus_error, residual)
        check(residual < 1.0e-7, name + " normalization correction")
        equal(p, historical["p"], name + " pressure")
        equal(G, historical["G"], name + " shear modulus")
        equal(mean("Z"), historical["Z"], name + " coordination")
        equal(mean("Z"), r["Z"], name + " reported coordination")
        check(len(keep) == historical["n_is_kept"], name + " historical sample count")
        check(r["n_pairs_stats"] == historical["n_pairs_stats"], name + " historical pair count")
        verify_stress(data / f"{name}_stress.csv.gz", r, keep)
        modes = read(data / f"{name}_modes.csv.gz")
        nrows += len(modes)
        freq_by_id = {pair: [] for pair in valid}
        groups = [[] for _ in range(P)]
        raw = []
        all_raw = []
        for m in modes:
            pair = key(m)
            check(pair in valid, name + " excluded ID")
            x, pr = float(m["omega"]), float(m["pr"])
            seq = freq_by_id[pair]
            check(
                int(m["k"]) == len(seq) and (not seq or x >= seq[-1]),
                name + " incomplete mode sequence",
            )
            check(
                x >= 0 and isfinite(x) and 0 < pr <= 1 and pr != 2 / N,
                name + " invalid omega/PR or tie",
            )
            seq.append(x)
            all_raw.append(x)
            if pr > 2 / N:
                raw.append(x)
                groups[pair[0]].append(x / D)
        check({len(s) for s in freq_by_id.values()} == {meta["k"]}, name + " wrong k")
        coverage = min(seq[-1] for seq in freq_by_id.values()) / D
        min_coverage = min(min_coverage, coverage)
        check(
            coverage > 0.10 and coverage * D > 0.1 * old_D,
            name + " insufficient frequency coverage",
        )
        equal(coverage, r["min_max_u"], name + " coverage")
        check(sum(x < 0.06 * D for x in raw) == r["n_filtered_lt_06"], name + " filtered CDF")
        check(
            sum(x < 0.10 * D for x in all_raw) - sum(x < 0.10 * D for x in raw) == r["n_ul_lt_10"],
            name + " removed CDF",
        )
        full_count = (3 * N - 3) * len(keep)
        equal(r["n_ul_lt_10"] / full_count, r["f_ul_lt_10"], name + " removed fraction", 1e-14)
        equal(
            r["n_filtered_lt_06"] / full_count / 0.06**5,
            r["F_filtered_06_over_u5"],
            name + " abundance",
        )
        for a, b in WINS:
            t = f"{a / 100:.3f}_{b / 100:.3f}wD"
            f = r["window_summary"][t]
            compare_fit(f, [u / D for u in raw], a / 100, b / 100, name + " " + t, r["s_ghet"])
            if t in historical.get("fits", {}):
                ref = historical["fits"][t]
                n, s, _, _ = estimator([x / old_D for x in raw], a / 100, b / 100)
                check(n == ref["n"], name + " archived n " + t)
                max_s_error = max(max_s_error, abs(s - ref["s"]))
                equal(s, ref["s"], name + " archived s " + t)
                recovered += 1
        if meta["pot"] in pools and meta["Tp"] == 0.10 and meta["rho"] == 1.0:
            pools[meta["pot"]].append((meta, groups, [x / old_D for x in raw], all_raw, D, old_D))
    total_pools = 0
    print(
        f"{len(manifest)} inventories, {attempted} attempts, {keep_total} retained, {nrows} modes"
    )
    print(f"Minimum across retained structures of maximum corrected u = {min_coverage:.9f}")
    print(f"{n_archived} runs match historical p, G and corrected K to absolute 1e-7")
    print(f"Max |K - (8 K_Born + K_old)/9| over all runs = {max_modulus_error:.3g}")
    print(f"{2 * len(manifest)} stress fits checked against pair and particle tables")
    print(f"{recovered} historical individual fits matched, max |delta s| = {max_s_error:.3g}")
    for pot, pair in pools.items():
        check(sorted(item[0]["N"] for item in pair) == [256, 1024], "missing size")
        for old, field in [(False, "pooled_N256_N1024"), (True, "original_scale_pooled")]:
            filtered = (
                [x for item in pair for x in item[2]]
                if old
                else [x for item in pair for grp in item[1] for x in grp]
            )
            unfiltered = [x / item[5 if old else 4] for item in pair for x in item[3]]
            for a, b in WINS:
                lo, hi = a / 100, b / 100
                t = f"{lo:.3f}_{hi:.3f}wD"
                row = summary[field][pot][t]
                label = f"{pot} {field} {t}"
                compare_fit(row, filtered, lo, hi, label, TARGET[pot])
                n, s, _, _ = estimator(unfiltered, lo, hi)
                check(n == row["n_unfilt"], label + " unfiltered count")
                equal(s, row["s_unfilt"], label + " unfiltered slope")
                total_pools += 1
                if old and t in reference["pooled"][pot]:
                    for k in ["s_eps1", "s_unfilt", "ks", "n_eps1"]:
                        equal(row[k], reference["pooled"][pot][t][k], label + " archived " + k)
                if not old and (a, b) in ((2, 6), (2, 7), (3, 8)):
                    verify_bootstrap(
                        [(item[0], item[1]) for item in pair],
                        row,
                        lo,
                        hi,
                        summary["bootstrap_replicates"],
                    )
                    print(
                        f"{pot:4} {lo:.2f}-{hi:.2f} n={row['n_eps1']:4} "
                        f"s={row['s_eps1']:.6f} SE={row['se_eps1']:.6f} "
                        f"p3={row['p_vs_3']:.6g} p4={row['p_vs_4']:.6g}"
                    )
    print(f"{total_pools} pooled fits checked, both scales, including unfiltered fits")
    print("9 corrected parent bootstrap SEs and percentile intervals checked")
    check_spectrum_diagnostics(data, by_name, failures, summary["pilot"])
    if "N256_minf_rho13" in by_name:
        check_pressure_response(root / "bulk_check.csv", samples)
    print("PASS")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data", type=Path, default=ROOT / "data")
    p.add_argument("--summary", type=Path, default=ROOT / "summary.json")
    a = p.parse_args()
    verify(ROOT, a.data, a.summary)
