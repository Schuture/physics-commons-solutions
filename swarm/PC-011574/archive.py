#!/usr/bin/env python3
"""Extract the historical audit inputs or re-pool them without any mode files.

Extract is only needed to compare with a copy of the originally posted summary.
The small input original_fits.json is distributed with the revision.
"""

import argparse
import csv
import json
import math
from pathlib import Path

HERE = Path(__file__).resolve().parent
WINDOWS = ((0.02, 0.05), (0.02, 0.06), (0.02, 0.07), (0.03, 0.08), (0.04, 0.10), (0.05, 0.10))
POTS = ("m2", "m3", "minf")


def tag(a, b):
    return f"{a:.3f}_{b:.3f}wD"


def extract(path):
    old = json.loads(Path(path).read_text())
    history = {
        "description": "Audit only. Extract from the pre-correction summary.json. "
        "Historical slopes used its Debye frequencies and PR*N > 2.",
        "runs": {},
        "pooled": {},
    }
    for r in old["runs"]:
        info = {
            key: r[key]
            for key in (
                "pot",
                "N",
                "Tp",
                "rho",
                "n_parents",
                "n_is_kept",
                "n_pairs_stats",
                "p",
                "G",
                "Z",
                "fnorm_max",
                "wD",
            )
        }
        # Kept solely to test the normalization change against a historical record.
        info["K_before_correction"] = r["K"]
        info["n_ul_below_w0"] = round(r["f_ul_below_w0"] * r["total_norm_modes"])
        if r["Tp"] == 0.1 and r["rho"] == 1 and r["pot"] in POTS:
            info["fits"] = fits = {}
            for a, b in WINDOWS:
                if (a, b) in ((0.02, 0.07), (0.03, 0.08), (0.04, 0.10)):
                    row = r["fits"]["eps_1"][f"{a:.2f}wD_{b:.2f}wD"]
                    n, s = row["n_modes"], row["s_mle"]
                else:
                    row = r["window_summary"][f"{a:.2f}_{b:.2f}wD"]
                    n, s = row["n_eps1"], row["s_eps1"]
                fits[tag(a, b)] = {"n": n, "s": s}
        history["runs"][r["prefix"]] = info
    for pot, group in old["pooled_N256_N1024"].items():
        history["pooled"][pot] = {
            t: {
                k: v[k]
                for k in (
                    "n_eps1",
                    "s_eps1",
                    "s_unfilt",
                    "ks",
                    "se_eps1",
                    "ci95",
                    "d2ll_vs_ghet",
                    "d2ll_vs_4",
                )
            }
            for t, v in group.items()
        }
    return history


def repool(history):
    """Invert each score to get the mean log(u/b), then add sufficient statistics."""
    for pot in POTS:
        pair = sorted(
            (r for r in history["runs"].values() if r["pot"] == pot and "fits" in r),
            key=lambda r: r["N"],
        )
        if [r["N"] for r in pair] != [256, 1024]:
            raise ValueError("Expected exactly two historical size strata")
        for a, b in WINDOWS:
            L = math.log(b / a)

            def mean(s):
                return L / math.expm1((1 + s) * L) - 1 / (1 + s)

            def logz(s):
                return math.log(-math.expm1(-(1 + s) * L) / (1 + s))

            rows = [r["fits"][tag(a, b)] for r in pair]
            n = sum(r["n"] for r in rows)
            z = sum(r["n"] * mean(r["s"]) for r in rows) / n
            lo, hi = 0.0, 10.0
            if not (mean(lo) < z < mean(hi)):
                raise ArithmeticError("Historical fit outside bisection bracket")
            for _ in range(64):
                mid = (lo + hi) / 2
                if mean(mid) > z:
                    hi = mid
                else:
                    lo = mid
            s = (lo + hi) / 2
            out = dict(
                pot=pot,
                lo=a,
                hi=b,
                n256=rows[0]["n"],
                s256=rows[0]["s"],
                n1024=rows[1]["n"],
                s1024=rows[1]["s"],
                n=n,
                s=s,
            )
            for label, null in [
                ("3", 3.0),
                ("4", 4.0),
                ("ghet", {"m2": 4.0, "m3": 11 / 3, "minf": 3.0}[pot]),
            ]:
                t = 2 * n * ((s - null) * z - logz(s) + logz(null))
                out["LR_vs_" + label] = t
                out["p_vs_" + label] = math.erfc(math.sqrt(t / 2))
            yield out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--extract", type=Path, help="Optional unmodified pre-correction summary.json")
    p.add_argument("--input", type=Path, default=HERE / "original_fits.json")
    p.add_argument("--output", type=Path, default=HERE / "archive_pool.csv")
    args = p.parse_args()
    if args.extract:
        args.input.write_text(json.dumps(extract(args.extract), indent=2, allow_nan=False) + "\n")
    data = list(repool(json.loads(args.input.read_text())))
    with args.output.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(data[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(data)
    for r in data:
        print(
            f"{r['pot']:4}  [{r['lo']:.2f},{r['hi']:.2f}] n={r['n']:4} s={r['s']:.6f} "
            f"p(3)={r['p_vs_3']:.4g} p(4)={r['p_vs_4']:.4g}"
        )
