#!/usr/bin/env python3
"""Compare the original scalar loops and the optional row sweeps on a small moving slab.

The shortened pulse, narrow domain and coarse grid here exercise the implementation.
They are never used to estimate the physical yields.
"""
import filecmp
import json
import os
from pathlib import Path
import subprocess
import platform
import tempfile

ROOT = Path(__file__).resolve().parent
WORK = Path(".tmp/pc1566")
BASE_FLAGS = ["-O3", "-march=native", "-ffp-contract=off", "-Wall", "-Wextra"]
EXTRA_FLAGS = ["-DROW_KERNEL", "-fopenmp-simd", "-fno-trapping-math"]
if platform.machine() in ("x86_64", "amd64"):
    EXTRA_FLAGS += ["-mprefer-vector-width=256"]


def compile_solver(binary, row=False):
    binary = Path(binary).resolve()
    binary.parent.mkdir(exist_ok=True, parents=True)
    cmd = ["gcc", *BASE_FLAGS, *(EXTRA_FLAGS if row else []), "-o", str(binary),
           str(ROOT / "maxwell_sbe_bor.c"), "-lm"]
    print(" ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)
    return binary


def compare():
    WORK.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=WORK) as tmp:
        d = Path(tmp)
        args = "--model A --use-sbe 1 --use-mw 1 --L 3 --W-mw 7 --Rmax 5.6 --dr 200 --dz 20 --t0 34 --fwhm 12 --T-max 125 --w0 2.5 --E0 4.32e9 --sr 2 --M-lin 12 --Nk 32 --diag-every 0 --save-planes 1".split()
        prefixes = [d / "scalar", d / "row"]
        for index, prefix in enumerate(prefixes):
            exe = compile_solver(prefix, row=bool(index))
            subprocess.run([str(exe), *args, "--out", str(prefix)], check=True)
        for suffix in ("_obsR.bin", "_obsT.bin", "_axial.bin"):
            if not filecmp.cmp(*(str(p) + suffix for p in prefixes), shallow=False):
                raise AssertionError("different data in " + suffix)
        meta = [json.loads(Path(str(p) + "_meta.json").read_text()) for p in prefixes]
        for m in meta:
            for field in ("wall_s", "sbe_wall_s", "peak_rss_mb"):
                m.pop(field)
        if meta[0] != meta[1] or meta[0]["n_shifts_fwd"] <= 0 or meta[0]["peak_sbe_slots"] <= 0:
            raise AssertionError("different or inactive run metadata")
        print(f"Identical traces, axial arrays and non-timing diagnostics over {meta[0]['Nt']} steps,"
              f" {meta[0]['n_shifts_fwd']} shifts, peak {meta[0]['peak_sbe_slots']} active nodes.")


if __name__ == "__main__":
    compare()
