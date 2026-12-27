"""Supplementary convergence and exact integer-core grid-alignment checks for
PC-007939 (removes boundary-cell aliasing on M1_graphene_smooth and verifies
converged c=3.0 M M0_bulk and k_max asymptotics).
"""

from __future__ import annotations
import json, os, sys, numpy as np
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
sys.path.insert(0, HERE)
from dielectric_models import debye_nm, eps_bulk_gp
from pb1d_solver import fit_window_lambda
from vpb_aniso_solver import solve_vpb_aniso

def _aligned_h_and_nz(h_min: float, h_max: float, dz: float, stride: int = 10):
    # Guarantee exact constant dz = 2*dz_step across all h so dead-layer cells align identically!
    k_lo = int(np.ceil(h_min / (2.0 * dz)))
    k_hi = int(np.floor(h_max / (2.0 * dz)))
    ks = np.arange(k_lo, k_hi + 1, stride)
    return 2.0 * ks * dz, 2 * ks

out = {}

# 1. Zero-aliasing integer-core scan for M1_graphene_smooth and M1b_iso at c=0.10 & 0.30 M (ew=4.0)
print("=== [1] Zero-aliasing constant-dz VPB scan (dz=0.015 nm exact, k_max=60) ===")
aligned_scans = {}
for c_M, h_lo, h_hi, stride in [(0.10, 2.0, 9.0, 20), (0.30, 1.6, 5.6, 12)]:
    eb = eps_bulk_gp(c_M, "NaCl"); lD = debye_nm(c_M, eb)
    dz = 0.015
    hs, nzs = _aligned_h_and_nz(h_lo, h_hi, dz, stride=stride)
    for m in ["M0_bulk", "M1_graphene_smooth", "M1b_graphene_iso_dead"]:
        excl = 0.125 if m == "M0_bulk" else None
        Pis = []; convs = []
        for h, nz in zip(hs, nzs):
            r = solve_vpb_aniso(float(h), c_M, model=m, eps_w=4.0, sigma_e_nm2=-0.088,
                                n_z=int(nz), n_k=72, k_max=max(60.0, 10.0 / lD),
                                width_nm=0.05, ion_excl_nm=excl, tol_scf=1e-7, max_iter=150)
            Pis.append(r["Pi_tot"]); convs.append(r["converged"])
        Pis = np.array(Pis)
        cs = CubicSpline(hs, np.log(Pis))
        lams = (-1.0 / cs(hs, 1)) / lD
        fit_far = fit_window_lambda(hs, Pis, 0.5 * (hs[0] + hs[-1]), float(hs[-1])) / lD
        aligned_scans[f"c{c_M}_{m}"] = {
            "h_nm": hs.tolist(), "dz_exact": dz, "Pi_tot": Pis.tolist(),
            "lam_over_lD": lams.tolist(), "fit_far_over_lD": float(fit_far),
            "all_converged": bool(all(convs)),
        }
        print(f"  c={c_M:.2f} {m:22s}: fit_far/lD={fit_far:.5f}, l/lD={[round(x,4) for x in lams]}, conv={all(convs)}")
out["aligned_scans"] = aligned_scans

# 2. Converged c=3.0 M M0_bulk dz & k_max convergence (with ion_excl=0.125, max_iter=200, mix=0.2)
print("\n=== [2] Converged c=3.0 M M0_bulk (h=1.6 nm, ew=4.0, sigma=-0.25) ===")
vpb_3M_m0 = []
for dz_t, km in [(0.025, 50.0), (0.015, 80.0), (0.01, 110.0), (0.007, 150.0)]:
    r = solve_vpb_aniso(1.6, 3.0, model="M0_bulk", eps_w=4.0, sigma_e_nm2=-0.250,
                        n_z=None, dz_target=dz_t, n_k=96, k_max=km, ion_excl_nm=0.125,
                        tol_scf=1e-7, max_iter=200, mix=0.20)
    row = {"dz_target_nm": dz_t, "k_max": km, "Pi_tot": r["Pi_tot"], "Pi_fl": r["Pi_fl"],
           "u_img_mid": r["u_img_mid"], "iters": r["iters"], "converged": r["converged"]}
    vpb_3M_m0.append(row)
    print(f"  dz={dz_t:.3f} km={km:5.1f}: Pi_tot={r['Pi_tot']:.6e}, Pi_fl={r['Pi_fl']:.6e}, u_img={r['u_img_mid']:.6e}, conv={r['converged']}({r['iters']})")
out["vpb_3M_m0_conv"] = vpb_3M_m0

# 3. Also check aligned dz=0.015 vs dz=0.0075 (2x refined!) for M1_graphene_smooth at c=0.30 M, h=3.6 & 4.8 nm
print("\n=== [3] Exact 2x dz refinement check on M1_graphene_smooth (c=0.30 M, ew=4.0) ===")
m1_03_dz = []
for dz in [0.03, 0.015, 0.0075]:
    r1 = solve_vpb_aniso(3.6, 0.30, model="M1_graphene_smooth", eps_w=4.0, sigma_e_nm2=-0.088,
                         n_z=int(round(3.6/dz)), n_k=72, k_max=60.0, width_nm=0.05, tol_scf=1e-7, max_iter=150)
    r2 = solve_vpb_aniso(4.8, 0.30, model="M1_graphene_smooth", eps_w=4.0, sigma_e_nm2=-0.088,
                         n_z=int(round(4.8/dz)), n_k=72, k_max=60.0, width_nm=0.05, tol_scf=1e-7, max_iter=150)
    eb = eps_bulk_gp(0.30, "NaCl"); lD = debye_nm(0.30, eb)
    eff = (1.2 / np.log(r1["Pi_tot"] / r2["Pi_tot"])) / lD
    row = {"dz_nm": dz, "Pi_3p6": r1["Pi_tot"], "Pi_4p8": r2["Pi_tot"], "eff_lam_3p6_4p8_over_lD": float(eff), "conv": r1["converged"] and r2["converged"]}
    m1_03_dz.append(row)
    print(f"  dz={dz:.4f}: Pi(3.6)={r1['Pi_tot']:.6e}, Pi(4.8)={r2['Pi_tot']:.6e}, eff_lam/lD={eff:.5f}, conv={row['conv']}")
out["m1_03_dz_conv"] = m1_03_dz

# 4. Print clean scientific-notation bj_conv and pb_tol_conv from convergence.json
c_old = json.load(open(os.path.join(DATA_DIR, "convergence.json")))
out["bj_conv"] = c_old["bj_conv"]
print("\n=== [4] Bjerrum quadrature ===")
for r in c_old["bj_conv"]:
    print(" ", r)

# 5. Check M3_fumagalli_aniso vs M3b_iso at c=0.30 M & 1.00 M with zero-aliasing exact dz=0.01 (h=2.8 vs 3.8 nm)
print("\n=== [5] Exact M3_aniso vs M3b_iso c=1.00 M (dz=0.01 aligned, h=3.0..4.0 nm, ew=4.0) ===")
m3_1M = {}
for m in ["M3_fumagalli_aniso", "M3b_fumagalli_iso"]:
    hs = np.array([3.0, 3.4, 3.8, 4.2])
    Pis = []
    for h in hs:
        r = solve_vpb_aniso(float(h), 1.00, model=m, eps_w=4.0, sigma_e_nm2=-0.088,
                            n_z=int(round(h/0.01)), n_k=72, k_max=60.0, width_nm=0.05,
                            tol_scf=1e-7, max_iter=200, mix=0.15)
        Pis.append(r["Pi_tot"])
    eb = eps_bulk_gp(1.00, "NaCl"); lD = debye_nm(1.00, eb)
    fit_l = fit_window_lambda(hs, np.array(Pis), 3.0, 4.2) / lD
    m3_1M[m] = {"h_nm": hs.tolist(), "Pi_tot": Pis, "fit_3p0_4p2_over_lD": float(fit_l)}
    print(f"  {m:22s}: Pi={[f'{x:.4e}' for x in Pis]}, fit(3.0-4.2)/lD={fit_l:.5f}")
out["m3_1M_aligned"] = m3_1M

with open(os.path.join(DATA_DIR, "convergence_extra.json"), "w") as f:
    json.dump(out, f, indent=2)
print("wrote data/convergence_extra.json")
