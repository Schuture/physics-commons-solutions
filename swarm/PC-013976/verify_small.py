#!/usr/bin/env python3
"""Compare a small C run with the finite-state calculation in indep_verify.py.

The C program's supported command is 'chain'. No earlier simulator version is
needed. Pass an optional path to an existing binary, or let this script build
a temporary one. The smoke-test tolerances are not statistical intervals.
"""
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from indep_verify import exact_arw

HERE = Path(__file__).resolve().parent


def exact_arw_stationary(n, lam, driving="center"):
    """Original callable interface. Solve the finite chain in floating point."""
    if driving != "center":
        raise ValueError("Only central driving is implemented")
    pi, rprob, _, ok = exact_arw(n, lam)
    assert ok
    return pi, rprob


def run_case(binary, n, lam, output, seed):
    M, T = 20, 10000
    pi, ref = exact_arw_stationary(n, lam)
    mean_occ = sum(bin(mask).count("1") * prob for mask, prob in enumerate(pi))
    args = [str(binary), "chain", str(n), str(lam), str(M), str(T),
            str(seed), str(output), "0"]
    subprocess.run(args, check=True, stdout=subprocess.DEVNULL)
    counts = np.zeros(len(ref), dtype=int)
    occ = jumps_out = 0
    for line in output.read_text().splitlines():
        if line.startswith("R "):
            _, distance, count, _, exits = line.split()
            counts[int(distance)] = int(count)
            jumps_out += int(exits)
        elif line.startswith("O "):
            _, number, count = line.split()
            occ += int(number) * int(count)
    assert counts.sum() == M * T
    max_diff = max(abs(counts / (M*T) - ref))
    rho_diff = abs(occ / (M*T) - mean_occ) / n
    # Mass balance telescopes separately in each chain.
    assert abs(jumps_out - M*T) <= n*M
    assert max_diff < 0.01 and rho_diff < 0.01
    print(f"n={n}, lambda={lam:.5g}, max extent PMF error {max_diff:.6f}, "
          f"density error {rho_diff:.6f}")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable checks.")
    # Place temporary files in the caller's working directory.
    with tempfile.TemporaryDirectory(dir=".") as tmp:
        work = Path(tmp).resolve()
        if len(sys.argv) > 1:
            binary = Path(sys.argv[1]).resolve()
        else:
            binary = work / "arw_sim"
            subprocess.run(["gcc", "-O3", "-Wall", "-Wextra", str(HERE / "arw_sim.c"),
                            "-lm", "-o", str(binary)], check=True)
        cases = [(3, 1.), (4, 1/3), (4, 1.), (4, .2), (5, 1/3), (5, 1.)]
        for i, (n, lam) in enumerate(cases):
            run_case(binary, n, lam, work / "small.dat", 12345 + i)


if __name__ == "__main__":
    main()
