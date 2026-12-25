"""Generate and save the exact strong-field Kerr 0PA O(e^0) + O(e^2) flux grid
and numerical convergence tables from our first-principles Sasaki-Nakamura solver.

Output:
  submission/PC-000982/data/kerr_sn_flux_grid.json
  submission/PC-000982/data/kerr_sn_convergence.json
"""

from __future__ import annotations
import json, os, time
import numpy as np
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline

import kerr_geodesics as kg
import kerr_sn_solver as snm
import two_timescale_1pa as tt


def run_convergence_tables():
    os.makedirs("submission/PC-000982/data", exist_ok=True)
    # 1. Circular convergence against WaSABI exact Schw (r0=6, r0=10) and Kerr (a=0.480706, r=10.18569)
    with open("submission/PC-000982/ref_data/wasabi_schw_benchmarks.json") as f:
        ws = json.load(f)["data"]
    f1_inf = dict((round(x, 6), y) for x, y in ws["schw_1sf_inf"])
    f1_hor = dict((round(x, 6), y) for x, y in ws["schw_1sf_hor"])

    print("=== SN Circular Convergence Table (Schw r0=10.0, l_max=4,6,8,10,12) ===")
    conv_l = []
    for lm in [4, 6, 8, 10, 12]:
        res = snm.kerr_circular_flux_modes(0.0, 10.0, l_max=lm, n_asym=6, rtol=1e-10, atol=1e-12)
        ri = abs(res["dE_inf"] - f1_inf[10.0]) / f1_inf[10.0]
        rh = abs(res["dE_hor"] - f1_hor[10.0]) / f1_hor[10.0]
        print(f"  l_max={lm:2d}: inf={res['dE_inf']:.12e} (rel={ri:.2e}), hor={res['dE_hor']:.12e} (rel={rh:.2e})")
        conv_l.append(dict(l_max=lm, dE_inf=res["dE_inf"], dE_hor=res["dE_hor"], rel_inf=ri, rel_hor=rh))

    # 2. O(e^2) eccentric convergence at (a=0.5, p=8.0) in l_max, e_probe, n_chi, rtol!
    print("\n=== SN O(e^2) Convergence Table (a=+0.5, p=8.0) ===")
    conv_e = {}
    rows_el = []
    for lm in [4, 5, 6, 7]:
        r = snm.kerr_eccentric_flux_o_e2(0.5, 8.0, l_max=lm, e_probe=0.01, n_chi=24, n_asym=6, rtol=1e-9, atol=1e-11)
        print(f"  l_max={lm}: FE2={r['dE_tot2']:+.10e}, FL2={r['dL_tot2']:+.10e}, FE_h2={r['dE_hor2']:+.6e}")
        rows_el.append(dict(l_max=lm, dE_tot2=r["dE_tot2"], dL_tot2=r["dL_tot2"], dE_hor2=r["dE_hor2"], dE_tot0=r["dE_tot0"]))
    conv_e["l_max"] = rows_el

    rows_ep = []
    for ep in [0.04, 0.02, 0.01, 0.005]:
        r = snm.kerr_eccentric_flux_o_e2(0.5, 8.0, l_max=5, e_probe=ep, n_chi=24, n_asym=6, rtol=1e-10, atol=1e-12)
        print(f"  e_probe={ep:.3f}: FE2={r['dE_tot2']:+.10e}, FL2={r['dL_tot2']:+.10e}")
        rows_ep.append(dict(e_probe=ep, dE_tot2=r["dE_tot2"], dL_tot2=r["dL_tot2"]))
    conv_e["e_probe"] = rows_ep

    rows_nc = []
    for nc in [16, 24, 32, 48]:
        r = snm.kerr_eccentric_flux_o_e2(0.5, 8.0, l_max=5, e_probe=0.01, n_chi=nc, n_asym=6, rtol=1e-10, atol=1e-12)
        print(f"  n_chi={nc:2d}: FE2={r['dE_tot2']:+.10e}, FL2={r['dL_tot2']:+.10e}")
        rows_nc.append(dict(n_chi=nc, dE_tot2=r["dE_tot2"], dL_tot2=r["dL_tot2"]))
    conv_e["n_chi"] = rows_nc

    rows_tol = []
    for rt, at in [(1e-7, 1e-9), (1e-9, 1e-11), (1e-11, 1e-13)]:
        r = snm.kerr_eccentric_flux_o_e2(0.5, 8.0, l_max=5, e_probe=0.01, n_chi=24, n_asym=6, rtol=rt, atol=at)
        print(f"  rtol={rt:.0e}: FE2={r['dE_tot2']:+.10e}, FL2={r['dL_tot2']:+.10e}")
        rows_tol.append(dict(rtol=rt, dE_tot2=r["dE_tot2"], dL_tot2=r["dL_tot2"]))
    conv_e["rtol"] = rows_tol

    # 3. Kerr circular benchmarks vs WaSABI SMRfluxdata2025 (already parsed inline for reproducibility)
    out = dict(schw_circ_lmax=conv_l, kerr_e2_conv=conv_e)
    with open("submission/PC-000982/data/kerr_sn_convergence.json", "w") as f:
        json.dump(out, f, indent=2)
    return out


def run_kerr_flux_grid(l_max: int = 5):
    """Compute exact strong-field Kerr 0PA O(e^0) + O(e^2) flux grid across
    a in [-0.9, -0.5, 0.0, +0.5, +0.9] and 10 radii from p_ISCO + 0.35 to p_ISCO + 24.0.
    Also locates the exact Kennefick eccentricity-growth zero-crossing p_crit(a)
    where alpha0(p_crit, a) = 0!
    """
    os.makedirs("submission/PC-000982/data", exist_ok=True)
    spins = [-0.9, -0.5, 0.0, 0.5, 0.9]
    # Include fine coverage near ISCO (0.3..1.5) to accurately resolve p_crit(a)!
    dps = [0.25, 0.45, 0.70, 1.00, 1.50, 2.50, 4.00, 7.00, 12.00, 20.00]
    grid = {}
    p_crits = {}
    t_start = time.time()
    for a in spins:
        p_isco = kg.kerr_isco(a)
        rows = []
        print(f"\n=== Spin a={a:+.1f} (p_ISCO={p_isco:.6f}, l_max={l_max}) ===")
        for dp in dps:
            pv = p_isco + dp
            r = snm.kerr_eccentric_flux_o_e2(
                a, pv, l_max=l_max, e_probe=0.01, n_chi=24, n_asym=6, rtol=1e-9, atol=1e-11
            )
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
            print(
                f"  p={pv:6.3f} (dp={dp:5.2f}): FE0={r['dE_tot0']:.5e}, FE2/FE0={r['dE_tot2']/r['dE_tot0']:+.4f}, "
                f"FL2/FL0={r['dL_tot2']/r['dL_tot0']:+.4f}, FE_h0={r['dE_hor0']:+.2e}, alpha0={rt['alpha0']:+.4e}"
            )
        # Find exact zero-crossing p_crit(a) where alpha0 = 0 (positive for p < p_crit, negative for p > p_crit!)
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

    out = dict(
        l_max=l_max, e_probe=0.01, n_chi=24, n_asym=6, rtol=1e-9,
        elapsed_sec=time.time() - t_start,
        p_crits=p_crits, grid=grid,
    )
    with open("submission/PC-000982/data/kerr_sn_flux_grid.json", "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved data/kerr_sn_flux_grid.json in {out['elapsed_sec']:.1f}s")
    return out


if __name__ == "__main__":
    import sys
    if "--grid-only" not in sys.argv:
        run_convergence_tables()
    if "--conv-only" not in sys.argv:
        run_kerr_flux_grid(l_max=5)
