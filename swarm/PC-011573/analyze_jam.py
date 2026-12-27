#!/usr/bin/env python3
"""Refit the reported windows and check participation from individual modes.

Uses NumPy and the standard library. By default, verifies the bundled replay.
Supply --input with a directory from simulate.py for other ensembles.
Use --out to save the actual calculations as CSV, and --compare to check
against the archived aggregates when using another input directory.
"""
import argparse
import csv
import gzip
import io
import json
import math
from pathlib import Path
import sys

import numpy as np

from audit import BASE, HEAD, LOW, MID, DZ_TAGS, close, cumulative_counts, frequencies, require
from simulate import grid

# Each entry gives the raw data, the directory of derived tables, and whether
# the archived aggregate values must be recovered. Keep the differing
# realizations separate from those that match the archive.
DIFF = BASE/"replay_difference"
BUNDLES = ((BASE/"runs", BASE, True), (DIFF, DIFF, False))
MATCH = "0.05_0.10wD"
DEBYE = (LOW, MID, HEAD, MATCH, "0.08_0.16wD")
# Settings that reproduce the reported configuration bootstrap SEs.
SETTINGS = {"wD": (400, 11), "dZ": (300, 19)}


def unpack(path):
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as src:
        return list(csv.DictReader(src))


def input_path(directory, label, kind):
    path = directory / f"{label}_{kind}.csv"
    compressed = path.with_suffix(".csv.gz")
    return compressed if compressed.exists() else path


def load_run(directory, design):
    name = design["label"]
    N = int(design["N"])
    p = float(design["p_target"])
    k = int(design["k_modes"])
    cfg = unpack(input_path(directory, name, "cfg"))
    modes = unpack(input_path(directory, name, "modes"))
    keys = [int(c["cid"]) for c in cfg]
    require(keys and keys == sorted(set(keys)) and 0 <= keys[0] <= keys[-1] < int(design["attempts"]),
            name+" invalid configuration IDs")
    kept = [c for c in cfg if c["stable"] == "1"]
    require(kept, name+" no retained configurations")
    for c in kept:
        require(abs(float(c["p"])/p-1) < 0.00501 and float(c["fnorm"]) <= 1e-8
                and min(float(c[key]) for key in ("G","K","lam_min")) > 1e-10,
                name+" stability or target mismatch")
        nr = int(c["N_nr"])
        require(0 < nr <= N, name+" invalid non-rattler count")
        close(c["dZ"], (2*int(c["N_b"])+6)/nr-6, name+" contact count", 1e-8)
    cids = np.array([int(c["cid"]) for c in kept])
    nc = len(kept)
    require(len(modes) == nc*k and all(int(m["cid"]) == cids[i//k] and int(m["k"]) == i%k
            for i, m in enumerate(modes)), name+" missing or unordered modes")
    w, pr = (np.array([float(m[key]) for m in modes]).reshape(nc, k)
             for key in ("omega", "pr"))
    require(np.isfinite(w).all() and (w > 0).all() and (np.diff(w, axis=1) >= 0).all()
            and ((pr > 0) & (pr <= 1)).all(), name+" invalid mode")
    require(np.allclose(w[:, 0]**2, [float(c["lam_min"]) for c in kept],
                        rtol=2e-8, atol=1e-13), name+" lowest eigenvalue")
    avg = {key: np.mean([float(c[key]) for c in kept])
           for key in ("p", "phi", "G", "K", "dZ", "dZ_raw")}
    wD, w1 = frequencies(N, avg["phi"], avg["K"], avg["G"])
    avg.update(n_stable=nc, n_total=len(cfg), wD=wD, w1=w1,
               wc_over_wD=w[:, -1].min()/wD, fnorm_max=max(float(c["fnorm"]) for c in kept),
               f_rattler=1-sum(int(c["N_nr"]) for c in kept)/(N*nc))
    total = sum(3*(int(c["N_nr"])-1) for c in kept)
    counts = (total, int((w <= .06*wD).sum()), int((w < .02*wD).sum()))
    # Reconstruct the original cumulative diagnostics with their original
    # labels. Each denominator counts all nontrivial degrees of freedom.
    for tag, u, select in (("all_05", .05, True), ("all_06", .06, True),
                           ("loc10_05", .05, pr <= .10),
                           ("npr40_06", .06, N*pr <= 40)):
        avg[f"F_{tag}_over_u5"] = ((w <= u*wD) & select).sum() / total / u**5
    return avg, w, pr, counts


def mean_unit_log(s, width):
    # For y = log(x/a)/log(b/a) on [0,1], the model is proportional to
    # exp(z*y). This is E[y]. All s in the archive bracket are above -1.
    z = (s+1)*width
    return -1/np.expm1(-z)-1/z


def slopes(counts, sums, width):
    """Invert the truncated-power score by bisection for all resamples at once."""
    y = sums/np.maximum(1, counts)
    lo, hi = np.full(len(y), -0.98), np.full(len(y), 25.)
    valid = ((counts >= 15) & (mean_unit_log(lo, width) <= y)
             & (y <= mean_unit_log(hi, width)))
    for _ in range(48):
        mid = (lo+hi)*0.5
        below = mean_unit_log(mid, width) < y
        lo, hi = np.where(below, mid, lo), np.where(below, hi, mid)
    return np.where(valid, (lo+hi)*0.5, np.nan)


def draws(nc, scale):
    times, seed = SETTINGS[scale]
    return np.random.default_rng(seed).integers(0, nc, size=(times, nc))


def refit(w, pr, N, scale, tag):
    lower, upper = map(float, tag[:-2].split("_"))
    a, b = lower*scale, upper*scale
    require(w[:, -1].min() >= b, tag+" exceeds available modes")
    passed = (w >= a) & (w <= b)
    c = passed.sum(axis=1)
    width = math.log(b/a)
    logsum = (np.log(w/a)*passed).sum(axis=1)/width
    idx = draws(len(w), tag[-2:])
    count_b = c[idx].sum(axis=1)
    sums_b = logsum[idx].sum(axis=1)
    s = slopes(np.r_[c.sum(), count_b], np.r_[logsum.sum(), sums_b], width)
    ok = np.isfinite(s[1:])
    slope = float(s[0]) if np.isfinite(s[0]) else None
    se = float(np.std(s[1:][ok], ddof=1)) if slope is not None and ok.sum() > 1 else None
    npr = N*pr[passed]
    return {"window": tag, "n": int(c.sum()), "configs_with_modes": int((c > 0).sum()),
            "s": slope, "se": se, "bootstrap_used": int(ok.sum()) if slope is not None else 0,
            "median_npr": float(np.median(npr)) if len(npr) else None,
            "n_npr_le_50": int((npr <= 50).sum()), "n_pr_le_0.10": int((pr[passed] <= 0.10).sum())}


def participation(w, pr, N, wD):
    """Same-window checks. Bootstrap the ratio of totals over configurations."""
    first = (w >= 0.05*wD) & (w < 0.08*wD)
    second = (w >= 0.08*wD) & (w <= 0.12*wD)
    H = first | second
    npr = N*pr
    idx = draws(len(w), "wD")
    row = {"n": int(H.sum()), "median_npr": float(np.median(npr[H]))}
    for t in (40, 50, 60):
        row[f"n_le_{t}"] = int((npr[H] <= t).sum())
    row.update(n_lower=int(first.sum()), n_lower_le_50=int((npr[first] <= 50).sum()),
               n_upper=int(second.sum()), n_upper_le_50=int((npr[second] <= 50).sum()))
    v = ((npr <= 50) & H).sum(axis=1)
    c = H.sum(axis=1)
    count_b = c[idx].sum(axis=1)
    ok = count_b > 0
    fracs_b = v[idx].sum(axis=1)[ok] / count_b[ok]
    # Repeated configuration IDs contribute the entire mode list each time.
    groups = [x[in_H] for x, in_H in zip(npr, H)]
    medians = [np.median(np.concatenate([groups[i] for i in sample])) for sample in idx[ok]]
    row["se_median_npr"] = float(np.std(medians, ddof=1))
    row["fraction_le_50"] = v.sum()/c.sum()
    row["se_fraction_le_50"] = float(np.std(fracs_b, ddof=1))
    return row


def verify(name, avg, rows, ref):
    for k, value in avg.items():
        close(value, ref[k], name+" "+k, tol=2e-8 if k != "fnorm_max" else 2e-20)
    require(set(rows) == set(ref["fits"]) | set(ref["wstar_fits"]) | {MATCH},
            name+" missing window")
    for tag, res in rows.items():
        if tag == MATCH:
            continue  # not supplied as an aggregate for the harmonic spheres
        r = ref["fits" if tag.endswith("wD") else "wstar_fits"][tag]
        for key in ("n", "n_npr_le_50", "n_pr_le_0.10", "s", "se"):
            if key in r:
                close(res[key], r[key], f"{name} {tag} {key}", tol=1e-6)
    close(rows[LOW]["median_npr"], ref["med_npr_02_06"], name+" L median", tol=1e-6)


def as_csv(rows):
    out = io.StringIO()
    writer = csv.DictWriter(out, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k: f"{v:.8g}" if isinstance(v, (float, np.floating)) else v
                         for k, v in row.items()})
    return out.getvalue()


def analyze(directory, compare):
    archive = json.loads((BASE/"summary.json").read_text(encoding="utf-8"))
    refs = {r["label"]: r for r in archive["runs"]}
    fits, checks = [], []
    for name, design in grid().items():
        if not any(input_path(directory, name, kind).exists() for kind in ("cfg", "modes")):
            continue
        ref = refs[name]
        N = int(design["N"])
        avg, w, pr, totals = load_run(directory, design)
        # Use the same rescaled intervals as the archive, including its omissions.
        tags = list(DEBYE)+[t for t in DZ_TAGS if t in ref["wstar_fits"]]
        rows = {tag: refit(w, pr, N, avg[tag[-2:]], tag) for tag in tags}
        if compare:
            verify(name, avg, rows, ref)
            require(totals == cumulative_counts(ref), name+" cumulative counts")
        elif directory == DIFF:
            original = (ref["n_stable"], ref["n_total"])
            observed = (avg["n_stable"], avg["n_total"])
            require(original != observed, name+" expected a different retained/tested count")
            print(f"{name} retained/tested: archived {original[0]}/{original[1]}, "
                  f"replayed {observed[0]}/{observed[1]}.")
        h = participation(w, pr, N, avg["wD"])
        require(h["n"] == rows[HEAD]["n"] and h["n_le_50"] == rows[HEAD]["n_npr_le_50"],
                name+" H mismatch")
        # Count only when the cutoff is covered by every stored mode list.
        x = w/avg["dZ"]
        limit = x[:, -1].min()
        below = x <= .03
        h["n_through_003_dZ"] = int(below.sum()) if limit >= .03 else None
        h["max_through_003_dZ"] = float(x[below].max()) if limit >= .03 and below.any() else None
        above = x[(x > .03) & (x <= limit)]
        h["first_above_003_dZ"] = float(above.min()) if above.size else None
        checks.append(dict(label=name, **h))
        fits.extend(dict(label=name, **item) for item in rows.values())
        print(f"{name:14s} {avg['n_stable']:3d}/{avg['n_total']:3d} retained, "
              f"H: s={rows[HEAD]['s']:.3f}, N*PR<=50: {h['n_le_50']}/{h['n']}, "
              f"median N*PR={h['median_npr']:.2f}")
    require(checks, "No run files found")
    return {"refits.csv": as_csv(fits), "participation.csv": as_csv(checks)}


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--input", type=Path, help="directory with *_cfg.csv and *_modes.csv (optionally .gz)")
    ap.add_argument("--out", type=Path, help="write CSVs to this directory")
    ap.add_argument("--compare", action="store_true", help="compare another replay to the archive")
    args = ap.parse_args()
    bundled = args.input is None
    groups = BUNDLES if bundled else [(args.input, BASE, args.compare)]
    for source, tables, compare in groups:
        if bundled and not compare:
            print("The following reruns differ from the archive. Checking them separately.")
        outputs = analyze(source, compare)
        for name, content in outputs.items():
            rel = tables.relative_to(BASE)/name
            if args.out:
                target = args.out/rel
                target.parent.mkdir(parents=True, exist_ok=True)
                target.write_text(content, encoding="utf-8")
            elif bundled:
                require((tables/name).read_text(encoding="utf-8") == content, str(rel)+" differs")
            else:
                sys.stdout.write(content)
        if compare:
            print("Archived counts, scales and corresponding fits checked for these runs.")
        elif bundled:
            print("Separate reruns checked against their own refits and participation tables.")


if __name__ == "__main__":
    main()
