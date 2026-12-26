#!/usr/bin/env python3
"""Optional independent decoder and rotation check for the two equal-mass runs.

Install the SXS Collaboration's sxs package and run download_data.py --focus
first. This test does not use the local reader, Wigner routine or peak finder.
The two collision axes are +x, so the m=0 projection is analytic.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from download_data import DATA_DIR, verify_files

HERE = Path(__file__).resolve().parent


def main():
    import sxs

    print("SXS reader", sxs.__version__)
    sources = json.loads((HERE / "nr_sources.json").read_text())
    raw = DATA_DIR / "sxs"
    with np.load(HERE / "nr_samples.npz", allow_pickle=False) as samples:
        for sid, lev in (("3994", 3), ("3994", 2), ("3994", 1), ("3991", 3)):
            verify_files(sid, sources[sid], False)
            tag = f"{sid}_Lev{lev}"
            cat = json.loads((raw / f"{tag}_metadata.json").read_text())
            axis = np.subtract(cat["initial_position1"], cat["initial_position2"])
            np.testing.assert_allclose(axis / np.linalg.norm(axis), [1., 0., 0.], atol=1e-12)
            for n in (2, 3, 4):
                file_name = "Strain_N2" if n == 2 else "ExtraWaveforms"
                group = None if n == 2 else f"/Strain_N{n}.dir"
                w = sxs.rpdmb.load(raw / f"{tag}_{file_name}.h5", group=group, metadata=cat,
                                   transform_to_inertial=True, drop_times_before="begin")
                t = np.asarray(w.t)
                indices = [w.index(2, m) for m in range(-2, 3)]
                news = CubicSpline(t, np.asarray(w)[:, indices], axis=0)(t, nu=1)
                # Spin-2 representation, m=0 along x. d^2_{0,0}(pi/2) = -1/2
                # and d^2_{+/-2,0}(pi/2) = sqrt(3/8). The m=+/-1 terms vanish.
                z = np.sqrt(3/8)*(news[:, 0] + news[:, 4]) - 0.5*news[:, 2]
                if n == 2:
                    around = np.abs(t-cat["common_horizon_time"]) <= 50.
                    k = np.argmax(np.sum(abs(news)**2, axis=1)*around)
                    u = (t-t[k])/cat["remnant_mass"]
                    keep = u >= -10
                    np.testing.assert_array_equal(u[keep], samples[tag+"_u"])
                    np.testing.assert_allclose(np.linalg.norm(news[keep], axis=1),
                                               samples[tag+"_norm"], rtol=1e-9, atol=1e-12)
                else:
                    np.testing.assert_array_equal(((t-t[k])/cat["remnant_mass"])[keep], u[keep])
                z = z[keep]
                delivered = samples[f"{tag}_N{n}"]
                np.testing.assert_allclose(delivered, z, rtol=1e-9, atol=1e-12)
                changes = []
                for uc in (150, 200, 250, 300, 350, 400, 450, 480):
                    if uc+2.5 > u[-1]:
                        continue
                    sel = np.abs(u[keep]-uc) <= 2.5
                    changes.append(abs(np.linalg.norm(z[sel])/np.linalg.norm(delivered[sel])-1))
                print(tag, f"N={n}", f"max |news difference| {max(abs(delivered-z)):.3g}",
                      f"max fractional RMS difference {max(changes):.3g}", flush=True)
                if max(changes) > 1e-6:
                    raise ValueError("Excessive RMS discrepancy")
    print("PASS  Independent SXS decoding, peak alignment and analytic rotation")


if __name__ == "__main__":
    main()
