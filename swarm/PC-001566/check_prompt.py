#!/usr/bin/env python3
"""Optional check of the original 20 um prompt reflection using the row build.

Run from the parent of submission. A shortened simulation has no usable transmitted
record. This script compares only the reflection monitor whose later values are
zero by design after it has left a unidirectionally moving window.
"""

from pathlib import Path
import argparse
import subprocess
import json
import run_sweep as runs
from review_spectra import read_map, band, profile_changes
import analyze_spectra as analysis
import numpy as np


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--reuse",
        action="store_true",
        help="reuse the existing check_prompt plane and metadata",
    )
    args = parser.parse_args()
    name = runs.THICK[20]
    p = runs.WORK / "check_prompt"
    if not args.reuse:
        exe = runs.compile_solver(runs.WORK / "prompt_solver", row=True)
        cmd = runs.build_command(exe, name)
        subprocess.run(cmd[:-2] + ["--T-max", "155", "--out", str(p)], check=True)
    m = json.loads(Path(str(p) + "_meta.json").read_text())
    ref = runs.ARCHIVE[name]["meta"]
    for k in (
        "L_um",
        "sr",
        "w0_um",
        "E0_Vm",
        "dz_nm",
        "dr_nm",
        "dt_as",
        "Rmax_um",
        "M_lin",
        "Nk",
        "eps_act",
        "eps_ret",
        "order4_z",
        "T2_fs",
        "use_mw",
        "use_sbe",
        "W_mw_um",
        "fp_echo",
        "Nslab",
        "record_stride",
        "Nr",
        "Nz_win",
        "Nz_glob",
        "fwhm_fs",
        "lam0_um",
        "model",
    ):
        assert m[k] == ref[k], k
    # Front buffer 2.80 um. Observation plane is 0.80 um before the slab.
    # No shift is shortened until the far-end dock. There is no reverse pass.
    start = runs.settings(name)["shift-chunk"] * m["n_shifts_fwd"]
    monitor = round((2.80 - 0.80) * 1000 / m["dz_nm"])
    assert not m["fp_echo"] and monitor <= start < m["Nz_glob"] - m["Nz_win"]
    er, ep, dt, dr = analysis.read_plane(str(p) + "_obsR.bin")
    n = ref["Nrec"]
    assert len(er) == len(ep) == m["Nrec"] == 7052 and n == 21846
    assert np.all(er[-1] == 0) and np.all(ep[-1] == 0) and len(er) < n
    print("Last window start and reflection monitor indices", start, monitor)

    # Restore the full window length *before* the Tukey multiplication.
    def extend(e):
        return np.pad(e, ((0, n - len(e)), (0, 0)))

    ff = analysis.compute_farfield(
        extend(er), extend(ep), dt, dr, r_pad_cut=84, nfft=32768, n_theta=46
    )
    d = {
        "q": ff["q"].astype("f4").astype(float),
        "theta_deg": ff["theta_deg"].astype("f4").astype(float),
        "SR_avg": ff["S_avg"],
    }
    old = read_map(name)
    np.testing.assert_array_equal(old["q"], d["q"])
    np.testing.assert_array_equal(old["theta_deg"], d["theta_deg"])
    print("Relative R flux difference", m["R_frac"] / ref["R_frac"] - 1)
    for h in (1, 3, 5, 7, 9):
        metrics = profile_changes(band(old, "R", h), band(d, "R", h))
        print(
            "Prompt R",
            h,
            "change in U (%), axis (%), joint L1 (%)",
            *(
                f"{metrics[k]:.8g}"
                for k in ("yield_change_pct", "axis_change_pct", "joint_L1_pct")
            ),
        )


if __name__ == "__main__":
    main()
