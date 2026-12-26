#!/usr/bin/env python3
"""Regression checks for the two umbrella proposal corrections.

This deterministic exercise uses a scaled lattice, not liquid measurements.
Run after compiling the C++ driver as described in README.md.
"""

import argparse
import csv
import json
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parent


def volume_run(binary, folder, archived, **overrides):
    out = folder / f"us_{int(archived)}.csv"
    options = dict(
        mode="us",
        bias_op="u",
        op0=-7.32,
        k_bias=1500,
        T=0.58,
        P=5.68,
        N=500,
        rho_init=1,
        eq_steps=0,
        quench_t=0,
        hmc_steps=0,
        vol_every=1,
        dv_max=0.006,
        us_eq=0,
        us_prod=40,
        sample_every=1,
        seed=14001,
        out=out,
    )
    options.update(overrides)
    if archived:
        options["archived_us"] = 1
    cmd = [str(binary)]
    for k, v in options.items():
        cmd.extend(["--" + k, str(v)])
    subprocess.run(cmd, check=True, capture_output=True, text=True)
    with out.open() as source:
        return list(csv.DictReader(source))


def exercise(binary, folder, archived):
    # No dynamics between volume proposals. Differences between the recorded
    # bias coordinate and u can therefore be traced to the volume updates.
    rows = volume_run(binary, folder, archived)
    assert len(rows) == 40 and len({r["u"] for r in rows}) > 1
    diff = [abs(float(r["u"]) - float(r["bias_cv"])) for r in rows]
    mismatches = sum(x > 0 for x in diff)
    assert mismatches > 0 if archived else mismatches == 0
    return dict(
        cycles=len(rows), printed_mismatches=mismatches, max_printed_difference=round(max(diff), 8)
    )


def acceptance(binary, folder):
    """Separate the Metropolis decision from the printed bias coordinate.

    A single proposal with the same seed and no integration. Both refresh
    methods consume the same Gaussian draws. At zero stiffness a compression
    is accepted. A strong restraint about the initial energy should suppress
    the same proposal. The fixed-K refresh alone cannot change this test.
    """
    opts = dict(seed=14005, us_prod=1, op0=-7.32103)
    values = {}
    for name, archived, stiffness in [
        ("unbiased", False, 0),
        ("archived", True, 1_000_000),
        ("corrected", False, 1_000_000),
    ]:
        (row,) = volume_run(binary, folder, archived, k_bias=stiffness, **opts)
        values[name] = dict(rho=float(row["rho"]), u=float(row["u"]))
    assert values["unbiased"] == values["archived"]
    assert values["unbiased"]["rho"] > 1.0
    assert values["corrected"]["rho"] == 1.0
    assert abs(values["corrected"]["u"] - opts["op0"]) < 1.0e-5
    return values


def verify(binary):
    test = subprocess.run(
        [str(binary), "--mode", "test"], check=True, text=True, capture_output=True
    )
    moments = {}
    for line in test.stdout.splitlines():
        if not line.startswith("US_REFRESH "):
            continue
        d = dict(x.split("=") for x in line.split()[1:])
        key = "archived" if d.pop("archived") == "1" else "corrected"
        moments[key] = {k: float(v) for k, v in d.items()}
    assert set(moments) == {"archived", "corrected"}
    assert moments["archived"]["normalized_second_moment"] < 1.0e-20
    assert abs(moments["corrected"]["normalized_second_moment"] - 1.0) < 0.10
    assert all(v["max_drift"] < 1.0e-10 for v in moments.values())
    (ROOT / ".tmp").mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=ROOT / ".tmp") as tmp:
        results = {
            name: exercise(binary, Path(tmp), name == "archived")
            for name in ["archived", "corrected"]
        }
        decision = acceptance(binary, Path(tmp))
    return dict(momentum_refresh=moments, volume_only=results, first_proposal=decision)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--binary", type=Path, default=ROOT / ".tmp" / "lj_spinodal")
    ap.add_argument("--out", type=Path, default=ROOT / "tables" / "sampler_checks.json")
    args = ap.parse_args()
    result = verify(args.binary.resolve())
    output = json.dumps(result, indent=2, allow_nan=False) + "\n"
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(output)
    print(output, end="")
