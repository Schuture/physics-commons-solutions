"""Finite-step sensitivity of the band classification on each retained vector.

Use all pairs that could enter the cutoff, including new contacts. Recompute
energies in extended precision and difference each pair before summing. The
original diagnostic (on initial pairs only) remains in modes.csv.
"""
import argparse
import csv
import math
import os
from pathlib import Path
import zipfile

os.environ.update(OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", OMP_NUM_THREADS="1")
import numpy as np

from analyze_tls import load_cfg

STEPS = (0.010, 0.005, 0.0025, 0.00125)


def audit_direction(cfg, vec, model, omega):
    i, j = np.triu_indices(cfg["N"], 1)
    a, b = cfg["sig"][i], cfg["sig"][j]
    sigma = (a+b)*0.5*(1-0.2*np.abs(a-b))
    r = cfg["pos"][j]-cfg["pos"][i]
    r -= cfg["L"]*np.rint(r/cfg["L"])
    r /= sigma[:, None]
    z = vec.reshape(-1, 3)
    v = (z[j]-z[i])/sigma[:, None]
    xc = 1.75 if model == 2 else 1.25
    # Triangle inequality, taking the largest displacement in any stencil.
    nearby = np.linalg.norm(r, axis=1) <= xc+2*max(STEPS)*np.linalg.norm(v, axis=1)
    r, v = r[nearby].astype(np.longdouble), v[nearby].astype(np.longdouble)
    q0 = np.longdouble(xc)**2
    terms = (((6, 1),), ((3, 1),), ((6, 4), (3, -4)))[model]
    for step in STEPS:
        h = np.longdouble(step)
        s = h*np.arange(-2, 3, dtype=np.longdouble)
        q = np.sum((r[None, :, :]+s[:, None, None]*v[None, :, :])**2, axis=2)
        active = q < q0
        exits = int(np.sum(active[2] & ~active.all(axis=0)))
        entries = int(np.sum(~active[2] & active.any(axis=0)))
        # In q=(r/sigma)^2 the C2 smoothing is the subtraction of the
        # second-order Taylor polynomial about q0 from each inverse power.
        u = q/q0 - 1
        potential = sum(c*(q**(-p) - q0**(-p)*(1-p*u+(p*(p+1)/2)*u**2))
                        for p, c in terms)
        potential[~active] = 0
        k = float(abs(np.diff(potential, 3, axis=0).mean(axis=0).sum())/h**3)
        chi = float(np.diff(potential, 4, axis=0).sum()/h**4)
        x = k/(math.sqrt(chi)*omega) if chi > 0 else None
        yield dict(h=step, exits=exits, entries=entries, kappa=k, chi=chi, x=x,
                   in_band=(math.sqrt(8/3) <= x <= math.sqrt(3)) if x is not None else None)


def write_audit(data):
    with (data/"modes.csv").open() as f:
        modes = list(csv.DictReader(f))
    with np.load(data/"directions.npz") as archive:
        vectors = archive["refined"]
    records = []
    with zipfile.ZipFile(data/"raw.zip") as source:
        for row, vec in zip(modes, vectors, strict=True):
            if row["keep"] != "True":
                continue
            name, ix = row["label"], int(row["cfg"])
            cfg = load_cfg(source.read(f"{name}/cfg_{ix:03d}.bin"))
            model = {"ipl12": 0, "ipl6": 1, "tlj": 2}[name.split("_")[0]]
            for step in audit_direction(cfg, vec, model, float(row["omega"])):
                records.append(dict(label=name, cfg=ix, seed=row["seed"], **step))
    with (data/"steps.csv").open("w", newline="") as f:
        out = csv.DictWriter(f, fieldnames=list(records[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(records)
    for h in STEPS:
        rs = [r for r in records if r["h"] == h]
        print(f"h={h:g}: {len(rs)} distinct, {sum(r['exits']+r['entries'] > 0 for r in rs)} "
              f"with cutoff crossings, {sum(r['chi'] <= 0 for r in rs)} nonpositive quartics, "
              f"{sum(bool(r['in_band']) for r in rs)} in band")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parent)
    write_audit(parser.parse_args().root/"data")
