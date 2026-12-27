#!/usr/bin/env python3
"""Check the conditional BAU forecast in the SHiP cells of window (a).

Uses matched_fisher.npz from window_reach.py. Retains the conventions of
run_bau_maps.py for experimental shifts and the reference x=0.7. Saves
all shifts and all x samples. No observed BAU is used as a cut or input.
"""

import argparse
import json
import time
from pathlib import Path
import numpy as np

import hnl_rates as hr
import revision_checks as rev
from small_splitting import yield_b
from window_reach import DATA, ETA, project, point_fisher, save

PARAMS = {"IC19": rev.IC19_HARDCODED, "IC24": rev.NUFIT60_IC24_SK}
NX = 12
X0 = 0.70


def eta_resolution(order, eta, delta):
    f = lambda v: hr.flavor_fractions_leading(order, v, delta=delta)
    derivative = (f(eta + 1.0e-3) - f(eta - 1.0e-3)) / 2.0e-3
    err = np.maximum([0.01, 0.01, 0.05] * f(eta), 1.0e-6)
    return float(min(0.5, 1.0 / np.sqrt(max(np.sum((derivative / err) ** 2), 1.0e-12))))


def propagate(order, M, U2, dM_eV, eta, cr, n=NX, **solver_options):
    mu = dM_eV / (1.0e9 * M)
    delta = hr.NUFIT60[order]["delta"]
    se = eta_resolution(order, eta, delta)
    step = np.deg2rad(15.0)

    def calc(x=X0, mass=M, mixing=U2, ratio=mu, phase=eta, cp=delta):
        return yield_b(order, mass, ratio, x, mixing, phase, cp, **solver_options)

    y0 = calc()
    den = abs(y0)
    assert den > 0 and np.isfinite(den)
    ys = [calc(x=x) for x in np.linspace(0.0, np.pi, n, endpoint=False)]
    changes = dict(
        M=[y0, calc(mass=M * 1.005)],
        U2=[y0, calc(mixing=U2 * 1.01)],
        eta=[calc(phase=eta - se), calc(phase=eta + se)],
        delta=[calc(cp=delta - step), calc(cp=delta + step)],
    )
    if cr is not None:
        changes["dM"] = [calc(ratio=mu * (1.0 - cr)), calc(ratio=mu * (1.0 + cr))]
    components = {
        key: float(abs(y[1] - y[0]) / den / (1 if key in ("M", "U2") else 2))
        for key, y in changes.items()
    }
    components["x"] = float(np.std(ys) / den)
    r = float(np.std(ys) / np.mean(np.abs(ys)))
    flip = bool(min(ys) < 0 < max(ys))
    best, real = None, None
    if cr is not None:
        best = float(np.sqrt(sum(s * s for k, s in components.items() if k != "delta")))
        real = float(np.hypot(best, components["delta"]))
    return dict(
        order=order,
        M_GeV=M,
        U2=U2,
        dM_eV=dM_eV,
        mu=mu,
        eta_rad=eta,
        delta_rad=float(delta),
        CR_rel=cr,
        sigma_eta_rad=se,
        Y0=y0,
        Yx=ys,
        shifts=changes,
        components=components,
        r_x=r,
        flip=flip,
        best=best,
        real=real,
        pass_real=bool(real is not None and real <= 0.5 and not flip),
    )


def summarize(rows, shape, axes):
    """Record each projection and extrema over actual passing cells."""
    ok = np.zeros(shape, dtype=bool)
    good = [r for r in rows if r["pass_real"]]
    for r in good:
        ok[tuple(r["index"])] = True
    out = project(*axes, ok)
    out["tested"] = len(rows)
    out["flip_count"] = sum(r["flip"] for r in rows)
    out["failed_indices"] = [r["index"] for r in rows if not r["pass_real"]]
    if good:
        for k in ["best", "real", "r_x", "Y0"]:
            out[k] = [min(r[k] for r in good), max(r[k] for r in good)]
        out["max_real_index"] = max(good, key=lambda r: r["real"])["index"]
    return out


def grid(label, order, f, checkpoint_dir=None):
    rev.set_nufit(PARAMS[label])
    key = label + "_" + order
    axes = (f["M"], 10.0 ** f["logU2"], 10.0 ** f["logdM"])
    mask, cr = f[key + "_selected"], f[key + "_cr"]
    rows = []
    t0 = time.time()
    checkpoint = None
    if checkpoint_dir is not None:
        checkpoint_dir.mkdir(parents=True, exist_ok=True)
        checkpoint = checkpoint_dir / (key + ".jsonl")
        if checkpoint.exists():
            rows = [json.loads(line) for line in checkpoint.read_text().splitlines()]
    for position, idx in enumerate(zip(*np.where(mask))):
        M, U2, dM = [float(axis[i]) for axis, i in zip(axes, idx)]
        if position < len(rows):
            prev = rows[position]
            assert prev["index"] == list(idx) and prev["order"] == order
            assert (prev["M_GeV"], prev["U2"], prev["dM_eV"]) == (M, U2, dM)
            assert len(prev["Yx"]) == NX and prev["eta_rad"] == ETA[order]
            assert prev["CR_rel"] == float(cr[idx])
            continue
        row = propagate(order, M, U2, dM, ETA[order], float(cr[idx]))
        row["index"] = [int(i) for i in idx]
        rows.append(row)
        if checkpoint is not None:
            with checkpoint.open("a") as fh:
                print(json.dumps(row, allow_nan=False), file=fh)
        if len(rows) % 10 == 0 or len(rows) == mask.sum():
            print(key, len(rows), "/", int(mask.sum()), f"{time.time() - t0:.1f}s", flush=True)
    assert len(rows) == mask.sum()
    summary = summarize(rows, mask.shape, axes)
    save(
        "cells_" + key + ".json",
        dict(dataset=label, eta_rad=ETA[order], n_x=NX, x0=X0, summary=summary, rows=rows),
    )
    print(key, summary["n"], summary.get("real"), summary.get("dM_eV"), flush=True)


def examples():
    """Off-grid benchmark checks, including cases that fail at the stated phase."""
    rev.set_nufit(PARAMS["IC19"])
    rows = []
    for order, M, U2, dM, eta in [
        ("IH", 0.75, 3e-8, 3.75e-7, 1.35),
        ("IH", 1.0, 3e-8, 5e-7, 1.35),
        ("IH", 1.5, 3e-8, 4.5e-7, 1.35),
        ("IH", 1.5, 1e-8, 5e-7, 1.35),
        ("IH", 1.0, 1e-7, 1e-6, 1.35),
        ("NH", 1.0, 3e-8, 5e-7, 0.50),
        ("NH", 1.0, 3e-8, 5e-7, 1.00),
        ("IH", 1.0, 1e-7, 1e-5, 1.52),
        ("IH", 1.0, 1e-7, 1e-5, np.pi / 2),
        ("IH", 1.0, 1e-7, 1e-5, 1.35),
        ("NH", 1.0, 1e-7, 1.0e-6, 1.00),
        ("NH", 1.5, 1.0e-8, 5.0e-7, 1.00),
    ]:
        det = point_fisher(order, M, U2, dM, eta)
        r = propagate(order, M, U2, dM, eta, det["CR_rel"] if det["detector_pass"] else None)
        r["detector"] = det
        print(order, M, U2, dM, eta, r["Y0"], r["best"], r["real"], det, flush=True)
        rows.append(r)
    save("matched_examples.json", dict(dataset="IC19", n_x=NX, x0=X0, rows=rows))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    keys = [lab + "_" + order for lab in PARAMS for order in ETA]
    p.add_argument(
        "--part", choices=["examples"] + keys, help="By default run the examples and all four grids"
    )
    p.add_argument(
        "--checkpoint-dir",
        type=Path,
        help="Resume a long grid job in a private directory for this run only.",
    )
    args = p.parse_args()
    try:
        if args.part in (None, "examples"):
            examples()
        with np.load(DATA / "matched_fisher.npz", allow_pickle=False) as f:
            for key in keys:
                if args.part in (None, key):
                    label, order = key.split("_")
                    grid(label, order, f, args.checkpoint_dir)
    finally:
        rev.set_nufit(PARAMS["IC19"])


if __name__ == "__main__":
    main()
