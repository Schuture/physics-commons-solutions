#!/usr/bin/env python3
"""Optional, read-only comparison with the original archive and arXiv v3 files.

Usage: python3 audit_sources.py --original ORIGINAL_JSON --ancillary DAT_DIRECTORY
Either external input can be checked on its own. Neither is needed to fit the model.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIELDS = ("file mode Ns a_g2T a_Ncg2T sigma_a dt t_H tau_cool dt_meas t_meas "
          "n_confs E2_norm plaq rms_frac cal_rms_frac end_gamma_bare end_gamma_bare_err lags").split()


def check_digest(path, digest):
    if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Source digest mismatch for {path.name}")


def check_histories(path):
    check_digest(path, "d3a39896cea1f5427d9e3353360f6b39c1fb524ca0ff96a9d40629f7fde7df7f")
    rows = json.loads(path.read_text())["lattice_runs"]
    selection = [{k: row[k] for k in FIELDS} for row in rows]
    if selection != json.loads((HERE / "lattice_lags.json").read_text()):
        raise ValueError("The packaged lag data differ from the original run records")
    print(f"Matched {len(rows)} runs with {sum(len(row['lags']) for row in rows)} lag records.")


def check_curves(folder):
    curves = []
    for kind, digest in [
        ("log", "7c002cc8fa3daebb96fbf5d63df84272eeefe54303f9d8b371d7ae2938feddfc"),
        ("pow", "5efc656f16258320187dadf35883b7b57915302a0dd27afc9b6ee0493032458f"),
    ]:
        path = folder / f"sphaleron_rate_2p1QCD_vs_T_ans_{kind}.dat"
        check_digest(path, digest)
        data = {}
        for line in path.read_text().splitlines():
            if line.strip() and not line.startswith("#"):
                t, v, e = map(float, line.split())
                data[t] = [v, e]
        curves.append(data)
    grid = sorted(set(range(200, 10001, 10)) | {365})
    expected = [[t] + curves[0][t] + curves[1][t] for t in grid]
    with (HERE / "bonanno_ancillary.csv").open() as f:
        reader = csv.reader(f)
        if next(reader) != ["T_MeV", "ans_log", "err_log", "ans_pow", "err_pow"]:
            raise ValueError("Unexpected column header")
        if expected != [list(map(float, row)) for row in reader]:
            raise ValueError("The packaged curve data differ from the originals")
    print(f"Matched both published values and errors at {len(grid)} temperatures.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--original", type=Path)
    parser.add_argument("--ancillary", type=Path)
    args = parser.parse_args()
    if not (args.original or args.ancillary):
        parser.error("supply --original or --ancillary or both")
    if args.original:
        check_histories(args.original)
    if args.ancillary:
        check_curves(args.ancillary)
