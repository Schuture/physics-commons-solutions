#!/usr/bin/env python3
"""Reproduce the effect of cycle extrapolation and the original tolerances.

The macro rows are deliberately invalid controls. The continuous denominator
is identical for "macro" and "cycles". The fractional-time replays integrate
through the end of shot 200 and the specified part of its OFF interval.
"""
import argparse
import csv
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parent
BIN = ROOT / "cd_sim"
FILE = ROOT / "data" / "controller_checks.csv"
BASE = dict(N_I=24, N_V=24, N_He=8, N_VH=12, T0=573, tau_p=1e-6,
            t_off=0.999999, K_avg=4.2e-8, rho_d=1.5e15, max_exact_pulses=10,
            macro_rel_tol=0.04, legacy_estimator=1)
BINDINGS = {"noHe": (0., 2.30), "dft": (8.8, 2.30), "xol": (8.8, -1.)}
LEVELS = (("macro", 0, 1e-4, 1e6), ("cycles", 1, 1e-4, 1e6), ("tight", 1, 1e-6, 1))

def original_checks():
    for duration, labels in ((200, BINDINGS), (1000, ("dft","xol"))):
        for setting, exact, rt, at in LEVELS:
            if duration == 1000 and setting == "tight":
                # Isolate the cycle shortcut here. The tolerance sweep uses 200 s.
                continue
            for kind in labels:
                he, eb = BINDINGS[kind]
                for pulse in (0, 1):
                    if setting == "macro" and not pulse:
                        continue
                    yield dict(BASE, tag=f"{kind}_{duration}_{setting}_{'p' if pulse else 'c'}",
                               he_appm_dpa=he, Eb_He1V1=eb, total_time=duration,
                               force_exact=exact, rtol=rt, atol=at, pulsed=pulse)
                if kind == "noHe" and exact:
                    for ms in (1,10):
                        yield dict(BASE, tag=f"noHe_200_{setting}_{ms}ms",
                                   he_appm_dpa=he, Eb_He1V1=eb, pulsed=1, force_exact=1,
                                   total_time=199.0 + BASE["tau_p"] + ms * 1e-3,
                                   rtol=rt, atol=at)

def run(reuse=False, groups=()):
    opts = list(original_checks())
    rows = {}
    if (reuse or groups) and FILE.exists():
        with FILE.open() as inp:
            rows = {r["tag"]: r for r in csv.DictReader(inp)}
    for job in opts:
        tag = job["tag"]
        if (reuse and tag in rows) or (groups and not any(g in tag for g in groups)):
            continue
        print(tag, flush=True)
        cmd = [str(BIN), *(f"{k}={v}" for k, v in job.items())]
        line, = csv.DictReader(subprocess.check_output(cmd, text=True).splitlines())
        del line["wall_s"]
        for name in ("he_appm_dpa", "Eb_He1V1", "force_exact", "rtol", "atol"):
            line[name] = job[name]
        rows[tag] = line
        with FILE.with_suffix(".part").open("w", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=line, lineterminator="\n")
            writer.writeheader()
            for x in opts:
                if x["tag"] in rows:
                    data = rows[x["tag"]]
                    # The command-line program prints times to eight significant
                    # digits. Retain the exact requested delay for fractional shots.
                    if x["tag"].endswith("ms"):
                        data["t_end"] = x["total_time"]
                    writer.writerow(data)
        FILE.with_suffix(".part").replace(FILE)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reuse", action="store_true")
    parser.add_argument("groups", nargs="*", help="only job tags containing one of these strings")
    args = parser.parse_args()
    run(args.reuse, args.groups)
