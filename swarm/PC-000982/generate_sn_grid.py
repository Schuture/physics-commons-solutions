"""Generate and save the numerical strong-field Kerr 0PA O(e^0) + O(e^2) flux grid
and numerical convergence tables from our first-principles Sasaki-Nakamura solver.

Output:
  data/kerr_sn_flux_grid.json
  data/kerr_sn_convergence.json
"""

from __future__ import annotations
from pathlib import Path
from functools import lru_cache
import argparse
import json
import numpy as np
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline

import kerr_geodesics as kg
import kerr_sn_solver as snm
import two_timescale_1pa as tt

BASE = Path(__file__).resolve().parent


def run_convergence_tables():
    (BASE / "data").mkdir(exist_ok=True)
    # Circular infinity and horizon fluxes vs the supplied Schwarzschild data.
    with open(BASE / "ref_data/wasabi_schw_benchmarks.json") as f:
        ws = json.load(f)["data"]
    f1_inf = dict((round(x, 6), y) for x, y in ws["schw_1sf_inf"])
    f1_hor = dict((round(x, 6), y) for x, y in ws["schw_1sf_hor"])

    print("=== SN Circular Convergence Table (Schw r0=10.0, l_max=4,6,8,10,12) ===")
    conv_l = []
    modes = snm.kerr_circular_flux_modes(0., 10., l_max=12, n_asym=6,
                                          rtol=1.e-10, atol=1.e-12)["by_l"]
    for lm in [4, 6, 8, 10, 12]:
        res = dict(dE_inf=sum(modes[l][0] for l in range(2, lm+1)),
                   dE_hor=sum(modes[l][1] for l in range(2, lm+1)))
        ri = abs(res["dE_inf"] - f1_inf[10.0]) / f1_inf[10.0]
        rh = abs(res["dE_hor"] - f1_hor[10.0]) / f1_hor[10.0]
        print(f"  l_max={lm:2d}: inf={res['dE_inf']:.12e} (rel={ri:.2e}), hor={res['dE_hor']:.12e} (rel={rh:.2e})")
        conv_l.append(dict(l_max=lm, dE_inf=res["dE_inf"], dE_hor=res["dE_hor"], rel_inf=ri, rel_hor=rh))

    # 2. O(e^2) eccentric convergence at (a=0.5, p=8.0) in l_max, e_probe, n_chi, rtol!
    print("\n=== SN O(e^2) Convergence Table (a=+0.5, p=8.0) ===")
    eccentric = lru_cache(maxsize=20)(snm.kerr_eccentric_flux_o_e2)
    conv_e = {}
    rows_el = []
    for lm in [4, 5, 6, 7]:
        r = eccentric(0.5, 8.0, l_max=lm, e_probe=0.01, n_chi=24, n_asym=6, rtol=1e-9, atol=1e-11)
        print(f"  l_max={lm}: FE2={r['dE_tot2']:+.10e}, FL2={r['dL_tot2']:+.10e}, FE_h2={r['dE_hor2']:+.6e}")
        rows_el.append(dict(l_max=lm, dE_tot2=r["dE_tot2"], dL_tot2=r["dL_tot2"], dE_hor2=r["dE_hor2"], dE_tot0=r["dE_tot0"]))
    conv_e["l_max"] = rows_el

    rows_ep = []
    for ep in [0.04, 0.02, 0.01, 0.005]:
        r = eccentric(0.5, 8.0, l_max=5, e_probe=ep, n_chi=24, n_asym=6, rtol=1e-10, atol=1e-12)
        print(f"  e_probe={ep:.3f}: FE2={r['dE_tot2']:+.10e}, FL2={r['dL_tot2']:+.10e}")
        rows_ep.append(dict(e_probe=ep, dE_tot2=r["dE_tot2"], dL_tot2=r["dL_tot2"]))
    conv_e["e_probe"] = rows_ep

    rows_nc = []
    for nc in [16, 24, 32, 48]:
        r = eccentric(0.5, 8.0, l_max=5, e_probe=0.01, n_chi=nc, n_asym=6, rtol=1e-10, atol=1e-12)
        print(f"  n_chi={nc:2d}: FE2={r['dE_tot2']:+.10e}, FL2={r['dL_tot2']:+.10e}")
        rows_nc.append(dict(n_chi=nc, dE_tot2=r["dE_tot2"], dL_tot2=r["dL_tot2"]))
    conv_e["n_chi"] = rows_nc

    rows_tol = []
    for rt, at in [(1e-7, 1e-9), (1e-9, 1e-11), (1e-11, 1e-13)]:
        r = eccentric(0.5, 8.0, l_max=5, e_probe=0.01, n_chi=24, n_asym=6, rtol=rt, atol=at)
        print(f"  rtol={rt:.0e}: FE2={r['dE_tot2']:+.10e}, FL2={r['dL_tot2']:+.10e}")
        rows_tol.append(dict(rtol=rt, dE_tot2=r["dE_tot2"], dL_tot2=r["dL_tot2"]))
    conv_e["rtol"] = rows_tol

    out = dict(schw_circ_lmax=conv_l, kerr_e2_conv=conv_e)
    with open(BASE / "data/kerr_sn_convergence.json", "w") as f:
        json.dump(out, f, indent=2)
    return out


def run_kerr_flux_grid(l_max=5, checkpoint=None, reuse_modes=False, spin=None):
    """Generate 50 flux samples and estimate the zero of the alpha0 spline."""
    (BASE / "data").mkdir(exist_ok=True)
    spins = [-0.9, -0.5, 0.0, 0.5, 0.9]
    allowed_spins = {str(a) for a in spins}
    # Sample more densely at small offsets from the circular ISCO.
    dps = [0.25, 0.45, 0.70, 1.00, 1.50, 2.50, 4.00, 7.00, 12.00, 20.00]
    grid = {}
    p_crits = {}
    options = dict(l_max=l_max, e_probe=0.01, n_chi=24, n_asym=6,
                   rtol=1e-9, atol=1e-11)
    if spin is not None:
        if spin not in spins or checkpoint is None:
            raise ValueError("A single spin requires a listed spin and an output checkpoint.")
        spins = [spins[spins.index(spin)]]
    circular = {}
    if reuse_modes:
        cached = json.loads((BASE / "data/circular_convergence.json").read_text())
        if cached["settings"]["l_max"] < l_max or any(
                cached["settings"][key] != options[key] for key in ("rtol", "atol", "n_asym")):
            raise ValueError("The circular mode table has different solver settings.")
        for key, samples in cached["points"].items():
            for sample in samples:
                circular[float(key), sample["p"]] = sample["dE_inf_hor_by_l_from_2"]
    if checkpoint and checkpoint.exists():
        partial = json.loads(checkpoint.read_text())
        if partial["settings"] != options:
            raise ValueError("Checkpoint uses different solver settings.")
        grid = partial["grid"]
        if not set(grid) <= allowed_spins or any(len(v) > len(dps) for v in grid.values()):
            raise ValueError("Checkpoint uses a different spin or radial grid.")
    for a in spins:
        p_isco = kg.kerr_isco(a)
        rows = grid.setdefault(str(a), [])
        print(f"\n=== Spin a={a:+.1f} (p_ISCO={p_isco:.6f}, l_max={l_max}) ===")
        for j, dp in enumerate(dps):
            pv = p_isco + dp
            if j < len(rows):
                if rows[j]["p"] != pv:
                    raise ValueError("Checkpoint uses a different radial grid.")
                continue
            r = snm.kerr_eccentric_flux_o_e2(a, pv, **options,
                                               circular_by_l=circular.get((a, pv)))
            rt = tt.flux_to_py_rates(pv, a, r["dE_tot0"], r["dE_tot2"], r["dL_tot0"], r["dL_tot2"])
            row = dict(
                p=pv, dp=dp,
                dE_inf0=r["dE_inf0"], dE_hor0=r["dE_hor0"], dE_tot0=r["dE_tot0"],
                dE_inf2=r["dE_inf2"], dE_hor2=r["dE_hor2"], dE_tot2=r["dE_tot2"],
                dL_inf0=r["dL_inf0"], dL_hor0=r["dL_hor0"], dL_tot0=r["dL_tot0"],
                dL_inf2=r["dL_inf2"], dL_hor2=r["dL_hor2"], dL_tot2=r["dL_tot2"],
                f0=rt["f0"], f2=rt["f2"], alpha0=rt["alpha0"],
            )
            rows.append(row)
            if checkpoint:
                tmp = checkpoint.with_suffix(".new")
                tmp.write_text(json.dumps(dict(settings=options, grid=grid), allow_nan=False))
                tmp.replace(checkpoint)
            print(
                f"  p={pv:6.3f} (dp={dp:5.2f}): FE0={r['dE_tot0']:.5e}, FE2/FE0={r['dE_tot2']/r['dE_tot0']:+.4f}, "
                f"FL2/FL0={r['dL_tot2']/r['dL_tot0']:+.4f}, FE_h0={r['dE_hor0']:+.2e}, alpha0={rt['alpha0']:+.4e}"
            )
        # Interpolated zero crossing, not the zero of a converged rate.
        ps = np.array([x["p"] for x in rows])
        al = np.array([x["alpha0"] for x in rows])
        p_crit = None
        for i in range(len(ps) - 1):
            if al[i] * al[i + 1] <= 0.0:
                sp_al = CubicSpline(ps, al)
                p_crit = float(brentq(sp_al, ps[i], ps[i + 1], xtol=1e-8))
                break
        p_crits[str(a)] = dict(p_isco=float(p_isco), p_crit=p_crit, dp_crit=(p_crit - p_isco if p_crit else None))
        print(f"  => Kennefick zero-crossing: p_crit={p_crit} (dp_crit={p_crit - p_isco if p_crit else None})")
        grid[str(a)] = rows

    # Keep the published spin order even when a checkpoint began with one spin.
    out = dict(**options, p_crits=p_crits, grid={str(a): grid[str(a)] for a in spins})
    if spin is not None:
        return out
    (BASE / "data/kerr_sn_flux_grid.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n")
    print("Saved data/kerr_sn_flux_grid.json")
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--grid-only", action="store_true")
    mode.add_argument("--conv-only", action="store_true")
    parser.add_argument("--checkpoint", type=Path, help="Optional restart file for the grid.")
    parser.add_argument("--reuse-modes", action="store_true",
                        help="Reuse compatible circular modes from circular_convergence.json.")
    parser.add_argument("--spin", type=float,
                        help="Compute just this spin in the checkpoint without replacing the grid.")
    args = parser.parse_args()
    if not args.grid_only:
        run_convergence_tables()
    if not args.conv_only:
        run_kerr_flux_grid(checkpoint=args.checkpoint, reuse_modes=args.reuse_modes, spin=args.spin)
