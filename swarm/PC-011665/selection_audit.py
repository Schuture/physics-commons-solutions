#!/usr/bin/env python3
"""Independent audit of the overlap rule, including the former float comparison.

Run with --counts for a Python standard library calculation using the decimal
tokens in the input file. The default also checks run_fits.prepare_datasets for
each scheme and writes data/bin_selection.json. --check compares to that file.
"""
import argparse
from collections import Counter
from decimal import Decimal
import json
from pathlib import Path


DATA = Path(__file__).resolve().parent / "data"
PRIMARY = "ME35_6Q_0.15"
FIXED = "ME35_05_0.15"
WINDOWS = {
    f"ME35_6Q_{t}": (None, t)
    for t in ("0.12", "0.15", "0.18", "0.22", "0.25", "0.30", "0.33")
}
WINDOWS[FIXED] = ("0.05", "0.15")


def old_keep(b, Q, lower, upper):
    """Reproduce the original binary64 test for comparison only."""
    lo, hi = float(b["tau_lo"]), float(b["tau_hi"])
    tmin = 6.0 / float(Q) if lower is None else float(lower)
    overlap = max(0.0, min(hi, float(upper)) - max(lo, tmin))
    return hi > lo and overlap >= 0.5 * (hi - lo)


def decimal_status(b, Q, lower, upper):
    """Multiply through by Q, avoiding both a division and a rounded 6/Q."""
    lo, hi = b["tau_lo"], b["tau_hi"]
    if hi <= lo:
        return False, False
    left = Decimal(6) if lower is None else Decimal(lower) * Q
    right = Decimal(upper) * Q
    inside = max(0, min(Q * hi, right) - max(Q * lo, left))
    margin = 2 * inside - Q * (hi - lo)
    return margin >= 0, margin == 0


def summarize(rows, index_key):
    kept = [r for r in rows if r[index_key]]
    energies = sorted({r["Q_GeV"] for r in kept})
    return {
        "n_spectra": len(kept),
        "n_Q": len(energies),
        "Q_range_GeV": [min(energies), max(energies)],
        "n_pts": sum(len(r[index_key]) for r in kept),
        "zero_bins": [r["key"] for r in rows if not r[index_key]],
        "bins_by_experiment": dict(sorted(Counter(
            r["exp"] for r in kept for _ in r[index_key]
        ).items())),
    }


def audit_window(candidates, lower, upper):
    rows, added, dropped, ties = [], [], [], []
    for d in candidates:
        key = f"{d['exp']}_{float(d['Q'])}"
        idx, old_idx = [], []
        for i, b in enumerate(d["bins"]):
            old = old_keep(b, d["Q"], lower, upper)
            new, tie = decimal_status(b, d["Q"], lower, upper)
            if old:
                old_idx.append(i)
            if new:
                idx.append(i)
            if tie or new != old:
                detail = dict(key=key, index=i, tau_lo=float(b["tau_lo"]), tau_hi=float(b["tau_hi"]))
                if tie:
                    ties.append(detail)
                if new != old:
                    (added if new else dropped).append(detail)
        rows.append(dict(key=key, exp=d["exp"], Q_GeV=float(d["Q"]), indices=idx, old_indices=old_idx))
    return {
        "tau_min": "6 GeV / Q" if lower is None else float(lower),
        "tau_max": float(upper),
        "old": summarize(rows, "old_indices"),
        "revised": summarize(rows, "indices"),
        "added": added, "dropped": dropped, "exactly_half": ties,
        "spectra": rows,
    }


def make_audit():
    with (DATA / "thrust_hepdata.json").open() as f:
        hd = json.load(f, parse_float=Decimal)["datasets"]
    candidates = [d for d in hd if d["Q"] >= 35]
    return {
        "n_input": len(hd), "Q_min_cut_GeV": 35, "n_after_Q_cut": len(candidates),
        "indexing": "Zero-based bin indices in thrust_hepdata.json. Former float test for comparison only.",
        "windows": {name: audit_window(candidates, *limits) for name, limits in WINDOWS.items()},
    }


def verify_masks(audit):
    """Check the fit input, including indices and the omission of empty spectra."""
    import run_fits as rf

    with (DATA / "thrust_hepdata.json").open() as f:
        hd = json.load(f)["datasets"]
    with (DATA / "pythia_migrations.json").open() as f:
        mig = json.load(f)
    for name, w in audit["windows"].items():
        lower, upper = WINDOWS[name]
        tmin = rf.lower_6Q if lower is None else lambda q: float(lower)
        expected = {r["key"]: r["indices"] for r in w["spectra"] if r["indices"]}
        for scheme in ("p", "E", "D"):
            data = rf.prepare_datasets(hd, mig, scheme=scheme, tau_min_fn=tmin, tau_max=float(upper))
            actual = {r["key"]: r["sel"].tolist() for r in data}
            if expected != actual or len(expected) != len(data):
                raise AssertionError((name, scheme, "bin index mismatch"))
            for field, value in rf.sample_info(data).items():
                if value != w["revised"][field]:
                    raise AssertionError((name, scheme, field, value, w["revised"][field]))
    check_thresholds(rf)


def check_thresholds(rf):
    """No blanket tolerance. Also catch a mistaken bin-centre test."""
    from math import nextafter

    def kept(lo, hi, left, right):
        return bool(rf.select_bin_mask([dict(tau_lo=lo, tau_hi=hi)], left, right)[0])

    cases = [
        ((0.14, 0.16, rf.lower_6Q(44), 0.15), True),
        ((0.14, 0.16, 0.14, nextafter(0.15, 0.0)), False),
        ((0.14, 0.16, 0.14, nextafter(0.15, 1.0)), True),
        ((0.04, 0.06, 0.05, 0.15), True),
        ((0.04, 0.06, nextafter(0.05, 1.0), 0.15), False),
        ((0.02, 0.04, rf.lower_6Q(200), 0.15), True),
        ((0.14, 0.16, 0.145, 0.155), True),
        ((0.14, 0.16, 0.146, 0.154), False),
        ((0.12, 0.16, rf.lower_6Q(44), 0.15), False),
        ((0.15, 0.15, 0.1, 0.2), False),
        ((0.16, 0.14, 0.1, 0.2), False),
        ((0.14, 0.16, 0.17, 0.15), False),
    ]
    for args, expected in cases:
        if kept(*args) != expected:
            raise AssertionError((args, expected))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    flags = ap.add_mutually_exclusive_group()
    flags.add_argument("--counts", action="store_true", help="print the independent counts only")
    flags.add_argument("--check", action="store_true", help="verify saved artifact and production masks")
    args = ap.parse_args()
    audit = make_audit()
    print(f"{audit['n_input']} inputs, {audit['n_after_Q_cut']} pass Q >= 35 GeV")
    for name, w in audit["windows"].items():
        old, revised = w["old"], w["revised"]
        print(f"{name:14}  spectra {old['n_spectra']} -> {revised['n_spectra']}  "
              f"bins {old['n_pts']} -> {revised['n_pts']}  "
              f"Q {revised['Q_range_GeV']} GeV  distinct Q {revised['n_Q']}  "
              f"added {len(w['added'])}  dropped {len(w['dropped'])}")
    p = audit["windows"][PRIMARY]
    print("Former empty spectra:", ", ".join(p["old"]["zero_bins"]))
    print("Revised empty spectra:", ", ".join(p["revised"]["zero_bins"]))
    print("Primary additions:", ", ".join(b["key"] for b in p["added"]))
    if args.counts:
        return
    verify_masks(audit)
    path = DATA / "bin_selection.json"
    if args.check:
        if json.loads(path.read_text()) != audit:
            raise AssertionError("Saved bin_selection.json differs from decimal audit")
    else:
        path.write_text(json.dumps(audit, indent=2, allow_nan=False) + "\n")
    print("Decimal and production masks agree for p, E and D. Threshold checks passed.")


if __name__ == "__main__":
    main()
