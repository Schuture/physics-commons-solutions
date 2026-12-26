"""Pilot calibration for the secondary, error-matched timing experiment.

Use the first default runs as pilots and a short additional sweep at
the vacuum case N=2. This diagnostic deliberately uses reference values. It is not a stopping rule for a new instance.
"""

import argparse
import json
from pathlib import Path
import subprocess
import sys
from study import DATA, HERE, OVERLAP, save


def vacuum_pilots(folder):
    # Here the numerical gradient threshold mattered more than the
    # one-point estimate. Evaluate a small fixed grid with a tighter solve.
    from maxwell_qcqp import build_2d_tm_qcqp
    from reduced import eliminate, solve_sparse
    from verify import FieldData

    f = FieldData(2)
    p = eliminate(build_2d_tm_qcqp(2))
    runs = []
    for mu in (1.102e-5, 1.08e-5, 1.06e-5, 1.05e-5, 1.075e-5):
        r = solve_sparse(p, target=1e-7, mu_end=mu)
        runs.append(dict(mu=mu, upper=f.bound(r["y"])["upper"], y=r["y"].tolist()))
    save(folder / "vacuum_pilots.json", runs)


def calibrated_mu(folder, N):
    def pilot(method):
        return json.loads((folder / f"{method}_{N:02d}_1.json").read_text())

    r = pilot("reference")["cert"]
    val = (r["lower"] + r["upper"]) / 2
    s, c = pilot("sparse"), pilot("polar")
    ratio = (c["cert"]["upper"] - val) / (s["cert"]["upper"] - val)
    if ratio <= 0:
        raise ArithmeticError("inconsistent calibration")
    if N == 2:
        trials = json.loads((folder / "vacuum_pilots.json").read_text())
        return min(trials, key=lambda x: abs(x["upper"] - c["cert"]["upper"]))["mu"]
    # Heuristic linear response in mu.
    return float(f"{s['mu_end'] * ratio:.4g}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--N", type=int, nargs="+", default=OVERLAP)
    p.add_argument("--reps", type=int, default=3)
    p.add_argument("--first", type=int, default=1)
    p.add_argument("--outdir", type=Path, default=DATA / "study")
    a = p.parse_args()
    for N in a.N:
        if N == 2:
            vacuum_pilots(a.outdir)
        v = calibrated_mu(a.outdir, N)
        print(f"N={N}  calibrated mu={v}", flush=True)
        if a.reps > 0:
            subprocess.run(
                [
                    sys.executable,
                    "-B",
                    str(HERE / "study.py"),
                    "--engine",
                    "sparse_matched",
                    "--N",
                    str(N),
                    "--mu-end",
                    str(v),
                    "--reps",
                    str(a.reps),
                    "--target",
                    "1e-7" if N == 2 else "1e-4",
                    "--outdir",
                    str(a.outdir),
                    "--first",
                    str(a.first),
                ],
                check=True,
            )
