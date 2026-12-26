#!/usr/bin/env python3
"""Recompute the finite-radius linear data used by compare_orders.py.

One Schwarzschild tortoise grid per configuration. The output is signed
radius-scaled news per unit eta in the Martel-Poisson asymptotic
normalization, sampled at fixed t-r_star.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from rwz_headon import evolve_radial_zerilli

HERE = Path(__file__).resolve().parent
FILE = HERE / "rwz_samples.npz"
# name -> dx, Gaussian standard deviation, u_post parameter (boundary placement),
# whether the first time step uses the initial acceleration
CONFIG = {
    "base": (0.20, 0.6, 550., True),
    "fine": (0.125, 0.6, 550., True),
    "narrow": (0.125, 0.4, 550., True),
    "wide": (0.125, 0.8, 550., True),
    "larger_domain": (0.20, 0.6, 950., True),
    "original_start": (0.20, 0.6, 550., False),
}
# Control at larger radii. Its span and order are varied in the analysis.
FAR = np.array([1200., 1350., 1500., 1650., 1800., 2000., 2250., 2500.,
                2800., 3200., 3600., 4000., 4400., 4800.])
TAU = np.arange(450., 1040.125, 0.25)
R0 = 100.


def tortoise(r):
    return r + 2. * np.log(r / 2. - 1.)


def evolve(name, labels):
    dx, width, post, half_start = CONFIG[name]
    # Near group: use nominal SXS coordinate radii as Schwarzschild r.
    # On the baseline also record a more distant control and a sensitivity
    # check using the same nominal labels as r_star instead.
    xobs = tortoise(labels)
    if name == "base":
        xobs = np.concatenate((xobs, tortoise(FAR), labels))
    wave = evolve_radial_zerilli(
        r0=R0, energy=1., r_obs_star=xobs, dr=dx, sigma=width, cfl=0.5,
        u_post=post, half_start=half_start,
    )
    x = wave["r_obs_star"]
    # Travel times in tau=t-x. Include the edge of the numerical Gaussian.
    pad = (np.ceil(8. * width / dx) + 3.) * dx
    earliest_return = min(tortoise(R0) - pad - 2 * wave["left"],
                          2 * wave["right"] - tortoise(R0) - pad - 2 * max(x))
    if earliest_return <= TAU[-1] or max(x) + TAU[-1] >= wave["t"][-2]:
        raise ValueError("Retarded time window too long")
    field = np.array([
        CubicSpline(wave["t"] - xi, yi, extrapolate=False)(TAU)
        for xi, yi in zip(x, wave["hdot20_over_nu"].T)
    ])
    if not np.all(np.isfinite(field)):
        raise ValueError("Time outside numerical solution")
    samples = {
        f"{name}_r": wave["r_obs"], f"{name}_x": x, f"{name}_news": field,
        f"{name}_return": np.asarray(earliest_return),
        f"{name}_params": np.array([dx, width, post, half_start]),
    }
    if name in ("base", "fine"):
        # Keep the full source history at three shells for a homogeneous
        # exterior evolution. The late-time series alone is insufficient.
        for label in (300, 627, 1200):
            j = list(labels).index(label)
            stop = np.searchsorted(wave["t"], x[j] + TAU[-1] + 1.)
            samples[f"{name}_history_{label}"] = wave["hdot20_over_nu"][:stop, j].copy()
    return samples


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--check", action="store_true", help="rerun and compare instead of writing")
    args = cli.parse_args()
    meta = json.loads((HERE / "nr_metadata.json").read_text())
    labels = np.array(meta["3994_Lev3"]["coordinate_radii"], float)
    data = {"tau": TAU, "labels": labels, "far": FAR}
    for tag, (dx, width, post, start) in CONFIG.items():
        print(f"{tag}: dx={dx}, width={width}, u_post={post}, half step={start}", flush=True)
        data.update(evolve(tag, labels))
    if args.check:
        with np.load(FILE, allow_pickle=False) as saved:
            assert data.keys() == set(saved.files)
            for key, values in data.items():
                np.testing.assert_allclose(values, saved[key], atol=2e-11, rtol=1e-8, err_msg=key)
        print("Verified all finite-radius linear data.")
    else:
        np.savez_compressed(FILE, **data)
        print("Wrote", FILE.name)


if __name__ == "__main__":
    main()
