#!/usr/bin/env python3
"""Constructive check of the slice definition. This is not liquid data.

At frame 8 three particles step by 0.35 and never return. All other positions
are constant. The six slice start frames are 1, 6, 11, 16, 21 and 26.
The smoothed start at 6 precedes the step and all checks at 11, 12, 13
follow it. At every later start the new position is already the reference.
Thus a persistent change can yield just one active slice. Two movers are
within 2.5 of each other, the third is isolated. None are in another mover's
initial CR cage (radius 1.45). The synthetic counts never enter the CSVs.
"""
import argparse
import csv
from pathlib import Path
import struct
import subprocess
import tempfile

def make_fixture(path):
    n, nf = 100, 35
    movers = {22, 66, 68}
    x = [i % 10 + 0.5 for i in range(n)]
    y = [i // 10 + 0.5 for i in range(n)]
    with path.open("wb") as f:
        # Same format as sim_2d_swap.cpp. No IS frames or actual temperature.
        f.write(struct.pack("=4i4dQ", 0x50433138, n, nf, 0, 10., 0., 2., 0.01, 1))
        f.write(struct.pack("=100f", *([1.] * n)))
        for t in range(nf):
            y_now = [yi + (0.35 if t >= 8 and i in movers else 0.) for i, yi in enumerate(y)]
            f.write(struct.pack("=200f", *x, *y_now))

def check(analyzer):
    with tempfile.TemporaryDirectory(dir=analyzer.parent) as tmp:
        path = Path(tmp) / "permanent_step.bin"
        make_fixture(path)
        command = [str(analyzer), "--traj", str(path), "--tag", "cr",
                   "--w_list", "5", "--a_list", "0.20", "--b_half", "1",
                   "--w_pers", "2", "--r_list", "2.5", "--k_list", "1"]
        output = subprocess.check_output(command, text=True)
    row, = list(csv.reader(output.splitlines()))
    if row[:3] != ["RATES", "CR", "a=0.20_R=2.50_K=1_b=1_wp=2"]:
        raise ValueError(f"Unexpected analysis output: {row}")
    sites, h, n0, n1, _, bu, _, bf, nu, du, nf, df = map(int, row[7:19])
    observed = (sites, h, n0, n1, bu, bf, nu, du, nf, df)
    expected = (500, 3, 497, 3, 3, 0, 1, 1, 2, 2)
    if observed != expected:
        raise ValueError(f"Expected {expected}, obtained {observed}")
    print(f"Permanent-step fixture passed. Three steps, no returns. "
          f"Switch-offs without neighbours {du}/{nu}, with neighbours {df}/{nf}.")

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("analyzer", type=Path, help="compiled analyze_excitations")
    check(parser.parse_args().analyzer.resolve())
