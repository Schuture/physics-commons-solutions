#!/usr/bin/env python3
"""Reproduce the Table 3.2 comparison and the four other points in the review.

This driver uses the posted dynamical_phonon_lge_realistic directly. All
frequencies, temperature brackets and Hartree states are in results_review.json.
A single point can be printed without modifying the archive, e.g.
    python3 review_points.py --point 9 1.0 1.75
"""
import os
for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS",
            "BLIS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

import argparse
import json
import math
from pathlib import Path

import numpy as np

from fix_n20_and_surface import solve_hartree_damped
from pairing_solver import (dynamical_phonon_lge_realistic,
                            extract_symmetrized_fs, static_bcs_realistic)
from swmc_hartree import G0_PH, solve_hartree

HERE = Path(__file__).resolve().parent
K_TO_EV = (1.0 / 11.60451812) * 1.e-3
TEMPS = (0.05, 0.1, 0.2, 0.5, 1.0, 2.0)
EXTRA = [(12, 1., 2.25), (16, 1., 2.60), (20, 1., 2.75)]
AUDIT = (12, 0.8, 1.30)


def load(name):
    return json.loads((HERE / name).read_text())


def save(name, obj):
    """Replace only after all requested rows are available."""
    path = HERE / name
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(obj, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def candidates():
    """Reference static data only. n=20 uses the separate damped scan."""
    scan = load("results_scan.json")
    groups = {n: [] for n in scan["ns"]}
    for r in scan["rows"]:
        n = r["n"]
        if n == 20 or not r["hartree_conv"]:
            continue
        if min(r["direct_gap_meV"], r["ef_minus_vb_meV"]) > 2.:
            groups[n].append(dict(n=n, D0=r["D0_V_nm"], ne=r["ne_1e12"],
                                  lam0=max(r["tier2_static"]["const_g0"]["lam0"].values()),
                                  sp_topo=r["sp_topo"], topo=r["topology"]))
    for r in load("results_n20_surface_clean.json")["n20_clean_grid"]:
        if r["conv"] and min(r["gap_meV"], r["ef_vb_meV"]) > 2.:
            groups[20].append(dict(n=20, D0=r["D0"], ne=r["ne"], lam0=r["lam0_g0"],
                                   sp_topo=r["sp_topo"], topo=r["topo"]))
    return groups


def selected():
    return {n: max(rows, key=lambda r: r["lam0"]) for n, rows in candidates().items()}


def field(n, D0, ne, *, grid=(28, 10, 8), tol=2e-5, damped=None, k_cut=1.6,
          T_eV=0.001, mix=None, fold_angles=False):
    """Use the original field, potential and chemical potential conventions."""
    if damped is None:
        damped = (n == 20)
    if damped:
        if k_cut != 1.6 or n > 20:
            raise ValueError("Damped controls here require k_cut=1.6 and n<=20.")
        mix = .10 if mix is None else mix
        h = solve_hartree_damped(n, D0, ne * .01, mix=mix, max_iter=180,
                                 T_eV=T_eV, tol=tol, fold_angles=fold_angles, grid=grid)
        gap, offset, conv, residual = (h["gap_meV"], h["ef_vb_meV"],
                                       h["conv"], h["res"])
    else:
        mix = .30 if mix is None else mix
        h = solve_hartree(n, D0, ne * .01, n_rin=grid[0], n_rout=grid[1],
                          n_th=grid[2], mix=mix, tol=tol, T_eV=T_eV, k_cut=k_cut,
                          fold_angles=fold_angles)
        gap, offset, conv, residual = (h["direct_gap_meV"], h["ef_minus_vb_meV"],
                                       h["converged"], h["residual_eV"])
    if not conv:
        raise RuntimeError(f"Hartree failed for {(n, D0, ne)} with residual {residual}")
    out = dict(n=n, D0=D0, ne=ne, solver="damped" if damped else "Anderson",
                grid=list(grid), k_cut=k_cut, T_eV=T_eV, mix=mix,
                tol_eV=tol, iterations=h["iters"], residual_eV=residual,
                converged=conv, gap_meV=gap, ef_vb_meV=offset,
                V_outer_meV=h["V_outer_meV"], mu_qm_eV=h["mu_qm_eV"],
                u_eV=h["u_eV"].tolist())
    if fold_angles:
        out["fold_angles"] = True
    return out


def mesh(n, wide=False):
    return dict(n_th=72, r_max=.78, n_r=280) if n == 20 or wide else dict(
        n_th=72, r_max=.68, n_r=260)


def contour(h, **grid):
    fs = extract_symmetrized_fs(h["n"], np.array(h["u_eV"]), h["mu_qm_eV"], **grid)
    if not fs["n_pts"]:
        raise RuntimeError(f"Empty pair contour for {(h['n'], h['D0'], h['ne'])}")
    return fs


def describe(fs):
    st = static_bcs_realistic(fs, G0_PH)
    lams = {k: v["lambda0"] for k, v in st["irreps"].items()}
    out = {k: fs[k] for k in ("topology", "n_pts", "rho_pair", "avg_delta_meV",
                               "avg_vF_vs", "min_r", "max_r", "avg_Bk2")}
    # Weight of the most heavily weighted symmetry orbit.
    out.update(lam0=max(lams.values()), lam0_by_m=lams,
               largest_orbit_share=float(6 * np.max(fs["wk"]) / fs["rho_pair"]))
    return out


def direct(fs, T=.1, g=G0_PH, m=1, cap=180, cutoff=5.5):
    val, info = dynamical_phonon_lge_realistic(
        fs, g, T * K_TO_EV, m_irrep=m, with_Z=True, n_omega_cap=cap,
        Lambda_over_O0=cutoff, use_exact_delta=True)
    return dict(T_K=T, m=m, g=g, cap=cap, target=cutoff, mu_Z=val, **info)


def crossing(points):
    """Highest sampled downward unit crossing using affine mu in log(T)."""
    pts = sorted(points, key=lambda p: p["T_K"])
    pairs = [(a, b) for a, b in zip(pts, pts[1:]) if a["mu_Z"] >= 1 > b["mu_Z"]]
    if not pairs:
        return None
    a, b = pairs[-1]
    lo, hi = a["T_K"], b["T_K"]
    x, y = a["mu_Z"], b["mu_Z"]
    estimate = lo * (hi / lo)**((x - 1.) / (x - y))
    return dict(lo_K=lo, hi_K=hi, mu_lo=x, mu_hi=y, log_interpolated_K=estimate)


def compute(n, D0, ne, role, source=None):
    h = field(n, D0, ne)
    assert min(h["gap_meV"], h["ef_vb_meV"]) > 2
    cfg = mesh(n)
    fs = contour(h, **cfg)
    info = describe(fs)
    r = dict(role=role, n=n, D0=D0, ne=ne, hartree=h, pair_grid=cfg, **info)
    if source is not None:
        r["selection_row"] = source
    r["g0"] = {str(m): direct(fs, m=m) for m in (1, 0, -1)}
    r["four_g0_over_n"] = direct(fs, g=G0_PH * (4. / n))
    if n == 20:
        r["g0_cap220"] = direct(fs, cap=220)
        r["four_g0_over_n_cap220"] = direct(fs, g=G0_PH * (4. / n), cap=220)
    if role == "density" and n < 20:
        wide = contour(h, **mesh(n, wide=True))
        r["wide"] = dict(**describe(wide), pair_grid=mesh(n, wide=True), g0=direct(wide))
    # Match the original follow-up temperature convention separately from cap 180.
    r["temperatures"] = [direct(fs, T=t, cap=280) for t in TEMPS]
    tc = crossing(r["temperatures"])
    r["coarse_crossing"] = tc
    extra_t = []
    # Refine the two leading crossings. The frequency count is integer, so
    # keep the measured endpoint values and do not claim a high precision root.
    if tc and n in (8, 9):
        lo, hi = tc["lo_K"], tc["hi_K"]
        while hi - lo > .005:
            t = .5 * (lo + hi)
            p = direct(fs, T=t, cap=280)
            extra_t.append(p)
            if p["mu_Z"] >= 1:
                lo = t
            else:
                hi = t
    r["extra_temperatures"] = extra_t
    r["crossing"] = crossing(r["temperatures"] + extra_t)
    return r


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--point", nargs=3, metavar=("N", "D0", "NE"),
                        help="print a single evaluation, without writing files")
    args = parser.parse_args()
    if args.point:
        n, d, ne = args.point
        print(json.dumps(compute(int(n), float(d), float(ne), "custom"), indent=2))
        return
    run_table()


def run_table():
    """Regenerate all review records from the two input scans."""
    best = selected()
    jobs = [(n, best[n]["D0"], best[n]["ne"], "table", best[n]) for n in
            (9, 5, 7, 8, 4, 6, 10, 12, 16, 20)]
    jobs[3:3] = [(*AUDIT, "audit", None)] + [(*p, "density", None) for p in EXTRA]
    rows = []
    for job in jobs:
        r = compute(*job)
        print(f"{r['role']:7} {r['n']:2} ({r['D0']},{r['ne']})",
              f"lambda0={r['lam0']:.6f} muZ={r['g0']['1']['mu_Z']:.6f}",
              f"4g0/n={r['four_g0_over_n']['mu_Z']:.6f}", r["crossing"], flush=True)
        rows.append(r)
        save("results_review_partial.json", rows)
    out = dict(units={"D0": "V/nm", "ne": "1e12 cm^-2", "g": "eV nm^2",
                      "rho_pair": "1/(eV nm^2)", "r": "1/nm"},
               selection="largest static lambda0 among converged gapped data, damped n=20",
               table=sorted((r for r in rows if r["role"] == "table"), key=lambda r: r["n"]),
               density=[r for r in rows if r["role"] == "density"],
               audit=next(r for r in rows if r["role"] == "audit"))
    save("results_review.json", out)
    (HERE / "results_review_partial.json").unlink()


if __name__ == "__main__":
    main()
