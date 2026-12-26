#!/usr/bin/env python3
"""Reproduce the superseded 25.2% and isolate the effect of matching radii.

This audit never writes result files. The old fit mixed different grid
spacings, aligned each observer to its sampled maximum, and used three
large tortoise radii. Only the final two columns match the nominal SXS
radii. See solution.md, section 3.1.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

import compare_orders as co
from rwz_headon import evolve_radial_zerilli

HERE = Path(__file__).resolve().parent


def previous(data, meta, centers):
    # Recreate the earlier uniform grid, median phase projection and
    # separately aligned waveforms. Do not use these for the new estimates.
    name = co.PRIMARY
    t = data[name + "_u"]
    grid = np.arange(10., max(t)-1., .2)
    news = CubicSpline(t, data[name + "_N2"], extrapolate=False)(grid)
    news /= round(meta[name]["eta"], 5)
    u = np.arange(10., 500., .5)
    nt = np.interp(u, grid, news)
    phase = np.median(np.angle(nt[(u >= 150.) & (u <= 350.)]))
    a = abs(np.interp(centers, u, (nt * np.exp(-1j*phase)).real))
    radii = np.array([1200., 2000., 3200.])
    values = []
    for radius, dx in zip(radii, (.25, .25, .30)):
        res = evolve_radial_zerilli(r0=100., u_post=520., dr=dx, sigma=.8,
                                    r_obs_star=radius, half_start=False)
        if res["u"][-1] < max(centers):
            raise ValueError("Missing historical observer samples")
        values.append(np.interp(centers, res["u"], res["hdot20_over_nu"]))
    # The historical linear signal is real. Projection onto the tail's
    # constant phase 0 or pi leaves its magnitude unchanged.
    fit = np.polynomial.polynomial.polyfit(1200./radii, values, 2)
    return a, abs(fit[0])


def main():
    data, raw = co.read_npz("nr_samples.npz"), co.read_npz("rwz_samples.npz")
    meta = json.loads((HERE/"nr_metadata.json").read_text())
    centers = (400, 480)
    old_nr, old_lin = previous(data, meta, centers)
    fits, peaks, _ = co.linear_fits(raw, meta)
    print("Superseded comparison, u=400 and 480")
    print("NR / eta", old_nr, "linear", old_lin)
    print("  u    original   far RMS    near point   near RMS   extraction shift (pp)")
    for u, a_old, b_old in zip(centers, old_nr, old_lin):
        a, b, e = co.paired(data, meta, fits, peaks, co.PRIMARY, 2, u)
        point = co.paired(data, meta, fits, peaks, co.PRIMARY, 2, u, half=0)[2]
        far = co.paired(data, meta, fits, peaks, co.PRIMARY, 3, u, group="far")[1]
        e_far = 100*(1 - far/a)
        e_old = 100*(1 - b_old/a_old)
        print(f"{u:3d}    {e_old:8.3f}   {e_far:7.3f}      {point:7.3f}    {e:7.3f}    {e-e_far:+7.3f}")
        np.testing.assert_allclose(e-e_far, 100*(1-b/far)*far/a, atol=1e-10, rtol=0)
        assert round(e_old, 1) == {400: 25.2, 480: 30.5}[u]
    print("All percentages use order-2 NR as denominator. Only the last difference varies just the linear fit.")


if __name__ == "__main__":
    main()
