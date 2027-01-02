"""Supplementary convergence and exact integer-core grid-alignment checks for
PC-007939 (removes boundary-cell aliasing on M1_graphene_smooth and verifies
converged c=3.0 M M0_bulk and k_max asymptotics).
"""

from __future__ import annotations
import json, os, sys, numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
sys.path.insert(0, HERE)
from dielectric_models import SALT_PARAMS, bjerrum_nm, debye_nm, eps_bulk_gp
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

# 6. Grid/cutoff convergence of M3 vs M3b noexcl Born-only (c=0.1 M, h=2..12 nm)
print("\n=== [6] Convergence of M3 vs M3b noexcl Born-only (c=0.1 M, h=2..12 nm, ew=4.0) ===")
noexcl_conv = {}
eb01 = eps_bulk_gp(0.10, "NaCl"); lD01 = debye_nm(0.10, eb01)
hs_ne = np.array([2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0])
for dz_t, km in [(0.02, 40.0), (0.01, 80.0)]:
    for m in ["M3_fumagalli_aniso", "M3b_fumagalli_iso"]:
        Pis = []; convs = []
        for h in hs_ne:
            r = solve_vpb_aniso(float(h), 0.10, model=m, eps_w=4.0, sigma_e_nm2=-0.088,
                                dz_target=dz_t, n_k=72, k_max=km, width_nm=0.05,
                                ion_excl_nm=0.125, include_dh_excess=False, max_iter=200, mix=0.25)
            Pis.append(r["Pi_tot"]); convs.append(r["converged"])
        Pis_arr = np.array(Pis)
        key = f"{m}_dz{dz_t}_km{int(km)}"
        noexcl_conv[key] = {
            "dz_target_nm": dz_t, "k_max": km, "h_nm": hs_ne.tolist(), "Pi_tot": Pis,
            "fit_4_8_over_lD": float(fit_window_lambda(hs_ne, Pis_arr, 4.0, 8.0) / lD01),
            "fit_6_10_over_lD": float(fit_window_lambda(hs_ne, Pis_arr, 6.0, 10.0) / lD01),
            "fit_8_12_over_lD": float(fit_window_lambda(hs_ne, Pis_arr, 8.0, 12.0) / lD01),
            "all_converged": bool(all(convs)),
        }
        print(f"  {key:36s}: fit(4-8)={noexcl_conv[key]['fit_4_8_over_lD']:.4f}, "
              f"fit(6-10)={noexcl_conv[key]['fit_6_10_over_lD']:.4f}, fit(8-12)={noexcl_conv[key]['fit_8_12_over_lD']:.4f}")
out["noexcl_born_conv"] = noexcl_conv

# 7. Point-2 sensitivity map: z_excl sweep (0.125..0.71 nm) at 0.1 M + 0.3 M Born-only M3 vs M3b
print("\n=== [7] Point-2 z_excl sweep (0.1 M) and 0.3 M Born-only Fumagalli M3 vs M3b ===")
zexcl_sweep = []
for zex in [0.125, 0.25, 0.40, 0.55, 0.71]:
    pair = {}
    for m in ["M3_fumagalli_aniso", "M3b_fumagalli_iso"]:
        Pis = []; convs = []
        for h in hs_ne:
            r = solve_vpb_aniso(float(h), 0.10, model=m, eps_w=4.0, sigma_e_nm2=-0.088,
                                dz_target=0.02, n_k=72, k_max=40.0, width_nm=0.05,
                                ion_excl_nm=zex, include_dh_excess=False, tol_scf=1e-7,
                                max_iter=250, mix=0.20)
            Pis.append(r["Pi_tot"]); convs.append(r["converged"])
        Pis_arr = np.array(Pis)
        pair[m] = {
            "fit_4_8_over_lD": float(fit_window_lambda(hs_ne, Pis_arr, 4.0, 8.0) / lD01),
            "fit_6_10_over_lD": float(fit_window_lambda(hs_ne, Pis_arr, 6.0, 10.0) / lD01),
            "fit_8_12_over_lD": float(fit_window_lambda(hs_ne, Pis_arr, 8.0, 12.0) / lD01),
            "n_neg": int(np.sum(Pis_arr < 0)), "all_converged": bool(all(convs)),
        }
    a, b = pair["M3_fumagalli_aniso"], pair["M3b_fumagalli_iso"]
    row = {
        "z_excl_nm": zex, "M3_aniso": a, "M3b_iso": b,
        "rel_diff_4_8_pct": abs(a["fit_4_8_over_lD"] - b["fit_4_8_over_lD"]) / b["fit_4_8_over_lD"] * 100.0,
        "rel_diff_6_10_pct": abs(a["fit_6_10_over_lD"] - b["fit_6_10_over_lD"]) / b["fit_6_10_over_lD"] * 100.0,
        "rel_diff_8_12_pct": abs(a["fit_8_12_over_lD"] - b["fit_8_12_over_lD"]) / b["fit_8_12_over_lD"] * 100.0,
    }
    zexcl_sweep.append(row)
    print(f"  z_excl={zex:.3f} nm: 4-8={a['fit_4_8_over_lD']:.4f}/{b['fit_4_8_over_lD']:.4f} ({row['rel_diff_4_8_pct']:.2f}%), "
          f"6-10={row['rel_diff_6_10_pct']:.2f}%, 8-12={row['rel_diff_8_12_pct']:.2f}%, conv={a['all_converged']}/{b['all_converged']}")

eb03 = eps_bulk_gp(0.30, "NaCl"); lD03 = debye_nm(0.30, eb03)
hs03_ne = np.array([2.0, 2.5, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 7.0, 8.0])
noexcl_03M = {}
for m in ["M3_fumagalli_aniso", "M3b_fumagalli_iso"]:
    Pis = []; convs = []
    for h in hs03_ne:
        r = solve_vpb_aniso(float(h), 0.30, model=m, eps_w=4.0, sigma_e_nm2=-0.088,
                            dz_target=0.02, n_k=72, k_max=40.0, width_nm=0.05,
                            ion_excl_nm=0.125, include_dh_excess=False, tol_scf=1e-7,
                            max_iter=300, mix=0.15)
        Pis.append(r["Pi_tot"]); convs.append(r["converged"])
    Pis_arr = np.array(Pis)
    noexcl_03M[m] = {
        "h_nm": hs03_ne.tolist(), "Pi_tot": Pis,
        "fit_4_6_over_lD": float(fit_window_lambda(hs03_ne, Pis_arr, 4.0, 6.0) / lD03),
        "fit_5_7_over_lD": float(fit_window_lambda(hs03_ne, Pis_arr, 5.0, 7.0) / lD03),
        "fit_6_8_over_lD": float(fit_window_lambda(hs03_ne, Pis_arr, 6.0, 8.0) / lD03),
        "neg_h": [float(x) for x in hs03_ne[Pis_arr < 0]],
        "all_converged": bool(all(convs)),
    }
    print(f"  0.3 M noexcl {m:20s}: fit(4-6)={noexcl_03M[m]['fit_4_6_over_lD']:.4f}, "
          f"fit(5-7)={noexcl_03M[m]['fit_5_7_over_lD']:.4f}, fit(6-8)={noexcl_03M[m]['fit_6_8_over_lD']:.4f}, conv={all(convs)}")
out["zexcl_sweep_01M"] = zexcl_sweep
out["noexcl_born_03M"] = noexcl_03M

# 8. Exact bulk 1-loop VPB density-fluctuation eigenmode & 3-4 M M1 charge/eps_b controls
print("\n=== [8] Bulk 1-loop VPB density-mode eigenmode & 3-4 M M1 charge/eps_b controls ===")
d_ion = SALT_PARAMS["NaCl"]["d_nm"]
one_loop_modes = []
for c_M, feps in [(1.0, None), (2.0, None), (3.0, None), (4.0, None), (3.0, 78.54), (4.0, 78.54)]:
    eb = feps if feps is not None else eps_bulk_gp(c_M, "NaCl")
    lD = debye_nm(c_M, eb); lB = bjerrum_nm(eb); kD = 1.0 / lD; g = kD * lB
    alpha_dh = g / (4.0 * (1.0 + kD * d_ion) ** 2)
    s_root = float(brentq(lambda s: 1.0 - alpha_dh - 0.25 * g * (np.log((2.0 + s) / (2.0 - s)) / s - 1.0), 1e-6, 2.0 - 1e-12))
    one_loop_modes.append({
        "c_M": c_M, "eps_b": round(eb, 3), "g": round(g, 4), "alpha_DH": round(alpha_dh, 5),
        "s_mu_over_kD": s_root, "lam_uimg_over_lD": 2.0 / s_root, "lam_fl_over_lD": 1.0 / s_root,
    })
    print(f"  1-loop mode c={c_M:.1f} M (eb={eb:.2f}, g={g:.3f}): lam_ui/lD={2.0/s_root:.4f}, lam_fl/lD={1.0/s_root:.4f}")

m1_highsalt_controls = {}
for label, c_M, sig, feps in [
    ("c3.0_sig050_GP", 3.0, -0.50, None),
    ("c4.0_sig050_GP", 4.0, -0.50, None),
    ("c3.0_sig025_eps78", 3.0, -0.25, 78.54),
    ("c4.0_sig025_eps78", 4.0, -0.25, 78.54),
]:
    eb = feps if feps is not None else eps_bulk_gp(c_M, "NaCl")
    lD = debye_nm(c_M, eb)
    hs_c = np.array([1.4, 1.8, 2.2, 2.6, 3.0, 3.4, 3.8])
    Pis = []; Pfls = []; uis = []; convs = []
    for h in hs_c:
        r = solve_vpb_aniso(float(h), c_M, model="M1_graphene_smooth", eps_w=4.0, sigma_e_nm2=sig,
                            eps_b=feps, n_z=int(round(h / 0.01)), n_k=72, k_max=100.0,
                            width_nm=0.05, tol_scf=1e-11, mix=0.10, max_iter=900)
        Pis.append(r["Pi_tot"]); Pfls.append(r["Pi_fl"]); uis.append(r["u_img_mid"]); convs.append(r["converged"])
    Pis_arr = np.array(Pis)
    pos_ivs = []
    for i in range(len(hs_c) - 1):
        if Pis_arr[i] > 0 and Pis_arr[i + 1] > 0:
            pos_ivs.append({"h_lo": float(hs_c[i]), "h_hi": float(hs_c[i + 1]),
                            "lam_over_lD": float((hs_c[i + 1] - hs_c[i]) / np.log(Pis_arr[i] / Pis_arr[i + 1]) / lD)})
    m1_highsalt_controls[label] = {
        "c_M": c_M, "sigma_e_nm2": sig, "eps_b": round(eb, 3), "lambda_D_nm": round(lD, 5),
        "h_nm": hs_c.tolist(), "Pi_tot": Pis, "Pi_fl": Pfls, "u_img_mid": uis,
        "pos_intervals": pos_ivs, "all_converged": bool(all(convs)),
    }
    print(f"  {label:18s}: conv={all(convs)}, Pi={[f'{p:+.2e}' for p in Pis]}, pos_ivs={[(d['h_lo'], d['h_hi'], round(d['lam_over_lD'], 4)) for d in pos_ivs]}")
out["one_loop_bulk_modes"] = one_loop_modes
out["m1_highsalt_controls"] = m1_highsalt_controls

# 9. Constant-potential (CP, phi0 = -50 mV) 3D VPB controls at 0.1 M and 3.0 M (ew = 4.0)
print("\n=== [9] Constant-Potential (CP, phi0=-50 mV) 3D VPB controls (0.1 M and 3.0 M) ===")
cp_vpb_controls = {}
for c_M, hs_cp, dz_cp, km_cp, hlo_cp, hhi_cp in [
    (0.10, np.array([2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0]), 0.02, 40.0, 5.0, 9.0),
    (3.00, np.array([1.8, 2.0, 2.2, 2.4, 2.6, 2.8, 3.0, 3.2, 3.4, 3.6, 3.8]), 0.01, 100.0, 3.0, 3.8),
]:
    eb = eps_bulk_gp(c_M, "NaCl"); lD = debye_nm(c_M, eb)
    for m in ["M0_bulk", "M1_graphene_smooth", "M1b_graphene_iso_dead", "M3_fumagalli_aniso", "M3b_fumagalli_iso"]:
        excl = 0.125 if m == "M0_bulk" else None
        Pis = []; convs = []
        for h in hs_cp:
            r = solve_vpb_aniso(float(h), c_M, model=m, eps_w=4.0, bc="CP", phi0_mV=-50.0,
                                n_z=int(round(h / dz_cp)), n_k=72, k_max=km_cp, width_nm=0.05,
                                ion_excl_nm=excl, tol_scf=1e-9 if c_M == 3.0 else 1e-7,
                                mix=0.10 if c_M == 3.0 else 0.25, max_iter=900 if c_M == 3.0 else 150)
            Pis.append(r["Pi_tot"]); convs.append(r["converged"])
        Pis_arr = np.array(Pis)
        fit_pos = float(fit_window_lambda(hs_cp, Pis_arr, hlo_cp, hhi_cp) / lD)
        neg_m = Pis_arr < 0
        fit_neg = float(fit_window_lambda(hs_cp[neg_m], -Pis_arr[neg_m], float(hs_cp[neg_m][0]), float(hs_cp[neg_m][-1])) / lD) if np.sum(neg_m) >= 3 else float("nan")
        last_iv = float((hs_cp[-1] - hs_cp[-2]) / np.log(Pis_arr[-2] / Pis_arr[-1]) / lD) if (Pis_arr[-1] > 0 and Pis_arr[-2] > 0) else float("nan")
        cp_vpb_controls[f"c{c_M}_{m}"] = {
            "c_M": c_M, "model": m, "h_nm": hs_cp.tolist(), "Pi_tot": Pis,
            "fit_far_over_lD": None if np.isnan(fit_pos) else fit_pos,
            "last_pos_iv_over_lD": None if np.isnan(last_iv) else last_iv,
            "fit_neg_over_lD": None if np.isnan(fit_neg) else fit_neg,
            "all_converged": bool(all(convs)),
        }
        print(f"  CP c={c_M:.1f} {m:22s}: conv={all(convs)}, fit_far={fit_pos:.4f}, last_iv={last_iv:.4f}, fit_neg={fit_neg:.4f}")
out["cp_vpb_controls"] = cp_vpb_controls

# 10. 3-4 M M1_graphene_smooth sign-stability & endpoint refinement audit
print("\n=== [10] 3-4 M M1_graphene_smooth sign-stability & endpoint refinement ===")
m1_endpoint_refinement = {}
hs_m1_full = np.round(np.arange(1.4, 3.61, 0.2), 6)
for c_M in [3.0, 4.0]:
    eb = eps_bulk_gp(c_M, "NaCl"); lD = debye_nm(c_M, eb)
    k_base = max(80.0, 12.0 / lD)
    # Full sweep at dz=0.005, n_k=96, k_max=160
    sw_pi, sw_fl, sw_ym, sw_conv = [], [], [], []
    for h in hs_m1_full:
        r = solve_vpb_aniso(float(h), c_M, model="M1_graphene_smooth", eps_w=4.0, bc="CC", sigma_e_nm2=-0.250,
                            n_z=int(round(h / 0.005)), n_k=96, k_max=160.0, width_nm=0.05,
                            tol_scf=1e-11, mix=0.10, max_iter=1200)
        sw_pi.append(r["Pi_tot"]); sw_fl.append(r["Pi_fl"]); sw_ym.append(r["y_mid"]); sw_conv.append(r["converged"])
    sw_pi_arr = np.array(sw_pi)
    neg_h = hs_m1_full[sw_pi_arr < 0]
    fit_neg_1p8_3p4 = float(fit_window_lambda(hs_m1_full, np.where(sw_pi_arr < 0, -sw_pi_arr, np.nan), 1.8, 3.4) / lD)
    fit_neg_1p8_3p2 = float(fit_window_lambda(hs_m1_full, np.where(sw_pi_arr < 0, -sw_pi_arr, np.nan), 1.8, 3.2) / lD)
    fit_neg_2p0_3p4 = float(fit_window_lambda(hs_m1_full, np.where(sw_pi_arr < 0, -sw_pi_arr, np.nan), 2.0, 3.4) / lD)
    fit_neg_1p8_3p6 = float(fit_window_lambda(hs_m1_full, np.where(sw_pi_arr < 0, -sw_pi_arr, np.nan), 1.8, 3.6) / lD) if c_M == 4.0 else float("nan")
    print(f"  c={c_M:.1f} M sweep (dz=0.005,nk=96,km=160): conv={all(sw_conv)}, neg_h={neg_h.tolist()}, "
          f"fit_neg(1.8-3.4)={fit_neg_1p8_3p4:.4f}, fit_neg(2.0-3.4)={fit_neg_2p0_3p4:.4f}")
    # Multi-resolution endpoint table
    fine_mix = 0.10 if c_M == 3.0 else 0.03
    fine_it = 1200 if c_M == 3.0 else 2500
    cfgs = [
        (0.01, 72, k_base, 0.10, 900),
        (0.01, 96, 160.0, 0.10, 1200),
        (0.005, 96, 160.0, 0.10, 1200),
        (0.005, 128, 240.0, 0.10, 1200),
        (0.005, 144, 320.0, 0.10, 1200),
        (0.0025, 96, 160.0, fine_mix, fine_it),
        (0.0025, 128, 320.0, fine_mix, fine_it),
    ]
    endpoints = {}
    for h in [1.4, 1.6, 1.8, 3.4, 3.6]:
        rows_h = []
        for dz, nk, km, mx, mi in cfgs:
            r = solve_vpb_aniso(float(h), c_M, model="M1_graphene_smooth", eps_w=4.0, bc="CC", sigma_e_nm2=-0.250,
                                n_z=int(round(h / dz)), n_k=nk, k_max=km, width_nm=0.05,
                                tol_scf=1e-11, mix=mx, max_iter=mi)
            rows_h.append({
                "dz_nm": dz, "n_k": nk, "k_max": round(km, 2),
                "Pi_tot": r["Pi_tot"], "Pi_fl": r["Pi_fl"], "y_mid": r["y_mid"],
                "converged": r["converged"], "iters": r["iters"],
            })
        endpoints[f"h{h:.1f}"] = rows_h
        signs = ["+" if row["Pi_tot"] > 0 else "-" for row in rows_h]
        pis_fmt = [f"{row['Pi_tot']:+.2e}" for row in rows_h]
        print(f"    c={c_M:.1f} M h={h:.1f}: signs={''.join(signs)}, Pi_tot={pis_fmt}")

    # Continuum-diagonal & ultra-fine (dz=0.00125 nm, k_max=640 nm^-1) endpoint checks
    cont_cfgs = (
        [
            (1.6, 0.00125, 160, 640.0, 0.03, 2500),
            (3.4, 0.0025,  144, 640.0, 0.10, 1200),
            (3.4, 0.00125,  96, 160.0, 0.10, 1200),
            (3.4, 0.00125, 128, 320.0, 0.03, 2500),
            (3.4, 0.00125, 160, 640.0, 0.03, 2500),
            (3.6, 0.0025,  144, 640.0, 0.10, 1200),
            (3.6, 0.00125,  96, 160.0, 0.10, 1200),
            (3.6, 0.00125, 128, 320.0, 0.03, 2500),
            (3.6, 0.00125, 160, 640.0, 0.03, 2500),
        ] if c_M == 3.0 else [
            (1.4, 0.0025,  160, 640.0, 0.03, 2500),
            (1.6, 0.0025,  160, 640.0, 0.03, 2500),
            (1.6, 0.00125,  96, 160.0, 0.02, 4000),
            (1.6, 0.00125, 160, 640.0, 0.02, 4000),
            (1.8, 0.0025,  160, 640.0, 0.03, 2500),
            (3.4, 0.0025,  160, 640.0, 0.03, 2500),
            (3.6, 0.0025,  160, 640.0, 0.03, 2500),
            (3.6, 0.00125,  96, 160.0, 0.02, 4000),
        ]
    )
    cont_rows = []
    for h, dz, nk, km, mx, mi in cont_cfgs:
        r = solve_vpb_aniso(float(h), c_M, model="M1_graphene_smooth", eps_w=4.0, bc="CC", sigma_e_nm2=-0.250,
                            n_z=int(round(h / dz)), n_k=nk, k_max=km, width_nm=0.05,
                            tol_scf=1e-11, mix=mx, max_iter=mi)
        row_c = {
            "h_nm": h, "dz_nm": dz, "n_k": nk, "k_max": km,
            "Pi_tot": r["Pi_tot"], "Pi_fl": r["Pi_fl"], "y_mid": r["y_mid"],
            "converged": r["converged"], "iters": r["iters"],
        }
        cont_rows.append(row_c)
        print(f"    cont c={c_M:.1f} M h={h:.1f} dz={dz:.5f} nk={nk} km={km:.0f}: Pi_tot={r['Pi_tot']:+.4e} conv={r['converged']}({r['iters']})", flush=True)

    m1_endpoint_refinement[f"c{c_M}"] = {
        "c_M": c_M, "lambda_D_nm": round(lD, 5),
        "sweep_dz005_nk96_km160": {
            "h_nm": hs_m1_full.tolist(), "Pi_tot": sw_pi, "Pi_fl": sw_fl, "y_mid": sw_ym,
            "all_converged": bool(all(sw_conv)),
            "neg_h_nm": neg_h.tolist(),
            "fit_neg_1p8_3p4_over_lD": fit_neg_1p8_3p4,
            "fit_neg_1p8_3p2_over_lD": fit_neg_1p8_3p2,
            "fit_neg_2p0_3p4_over_lD": fit_neg_2p0_3p4,
            "fit_neg_1p8_3p6_over_lD": None if np.isnan(fit_neg_1p8_3p6) else fit_neg_1p8_3p6,
        },
        "endpoints": endpoints,
        "continuum_diagonal": cont_rows,
    }
out["m1_highsalt_endpoint_refinement"] = m1_endpoint_refinement

# 11. Refined 3-4 M M3_fumagalli_aniso vs M3b_fumagalli_iso pair checks
print("\n=== [11] Refined 3.0 & 4.0 M M3 vs M3b comparisons ===")
lD4 = debye_nm(4.0, eps_bulk_gp(4.0, "NaCl"))
hs_m3_4 = np.array([3.2, 3.4, 3.6, 3.8])
m3_4M_refined = {}
for m in ["M3_fumagalli_aniso", "M3b_fumagalli_iso"]:
    pis, convs = [], []
    for h in hs_m3_4:
        r = solve_vpb_aniso(float(h), 4.0, model=m, eps_w=4.0, bc="CC", sigma_e_nm2=-0.250,
                            n_z=int(round(h / 0.005)), n_k=96, k_max=160.0, width_nm=0.05,
                            tol_scf=1e-11, mix=0.10, max_iter=900)
        pis.append(r["Pi_tot"]); convs.append(r["converged"])
    pis_arr = np.array(pis)
    f4 = float(fit_window_lambda(hs_m3_4, pis_arr, 3.2, 3.8) / lD4)
    f3 = float(fit_window_lambda(hs_m3_4, pis_arr, 3.4, 3.8) / lD4)
    iv = float((0.2 / np.log(pis_arr[2] / pis_arr[3])) / lD4)
    m3_4M_refined[m] = {
        "h_nm": hs_m3_4.tolist(), "Pi_tot": pis, "all_converged": bool(all(convs)),
        "fit_3p2_3p8_over_lD": f4, "fit_3p4_3p8_over_lD": f3, "iv_3p6_3p8_over_lD": iv,
    }
    print(f"  4.0 M (dz=0.005,km=160) {m:20s}: conv={all(convs)}, fit(3.2-3.8)={f4:.5f}, fit(3.4-3.8)={f3:.5f}, iv(3.6-3.8)={iv:.5f}")
a4, b4 = m3_4M_refined["M3_fumagalli_aniso"], m3_4M_refined["M3b_fumagalli_iso"]
m3_4M_refined["rel_diff_3p2_3p8_pct"] = abs(a4["fit_3p2_3p8_over_lD"] - b4["fit_3p2_3p8_over_lD"]) / b4["fit_3p2_3p8_over_lD"] * 100.0
m3_4M_refined["rel_diff_3p4_3p8_pct"] = abs(a4["fit_3p4_3p8_over_lD"] - b4["fit_3p4_3p8_over_lD"]) / b4["fit_3p4_3p8_over_lD"] * 100.0
m3_4M_refined["rel_diff_3p6_3p8_pct"] = abs(a4["iv_3p6_3p8_over_lD"] - b4["iv_3p6_3p8_over_lD"]) / b4["iv_3p6_3p8_over_lD"] * 100.0

# Further refined 4 M check (dz=0.0025, n_k=128, k_max=240) and 3 M check (dz=0.005, n_k=96, k_max=160)
m3_4M_dz0025 = {}
for m in ["M3_fumagalli_aniso", "M3b_fumagalli_iso"]:
    pis, convs = [], []
    for h in hs_m3_4:
        r = solve_vpb_aniso(float(h), 4.0, model=m, eps_w=4.0, bc="CC", sigma_e_nm2=-0.250,
                            n_z=int(round(h / 0.0025)), n_k=128, k_max=240.0, width_nm=0.05,
                            tol_scf=1e-11, mix=0.10, max_iter=1200)
        pis.append(r["Pi_tot"]); convs.append(r["converged"])
    pis_arr = np.array(pis)
    f4 = float(fit_window_lambda(hs_m3_4, pis_arr, 3.2, 3.8) / lD4)
    f3 = float(fit_window_lambda(hs_m3_4, pis_arr, 3.4, 3.8) / lD4)
    iv = float((0.2 / np.log(pis_arr[2] / pis_arr[3])) / lD4)
    m3_4M_dz0025[m] = {
        "h_nm": hs_m3_4.tolist(), "Pi_tot": pis, "all_converged": bool(all(convs)),
        "fit_3p2_3p8_over_lD": f4, "fit_3p4_3p8_over_lD": f3, "iv_3p6_3p8_over_lD": iv,
    }
    print(f"  4.0 M (dz=0.0025,km=240) {m:19s}: conv={all(convs)}, fit(3.2-3.8)={f4:.5f}, fit(3.4-3.8)={f3:.5f}, iv(3.6-3.8)={iv:.5f}")
a4f, b4f = m3_4M_dz0025["M3_fumagalli_aniso"], m3_4M_dz0025["M3b_fumagalli_iso"]
m3_4M_dz0025["rel_diff_3p2_3p8_pct"] = abs(a4f["fit_3p2_3p8_over_lD"] - b4f["fit_3p2_3p8_over_lD"]) / b4f["fit_3p2_3p8_over_lD"] * 100.0
m3_4M_dz0025["rel_diff_3p4_3p8_pct"] = abs(a4f["fit_3p4_3p8_over_lD"] - b4f["fit_3p4_3p8_over_lD"]) / b4f["fit_3p4_3p8_over_lD"] * 100.0
m3_4M_dz0025["rel_diff_3p6_3p8_pct"] = abs(a4f["iv_3p6_3p8_over_lD"] - b4f["iv_3p6_3p8_over_lD"]) / b4f["iv_3p6_3p8_over_lD"] * 100.0
m3_4M_refined["dz0025_nk128_km240"] = m3_4M_dz0025

lD3 = debye_nm(3.0, eps_bulk_gp(3.0, "NaCl"))
hs_m3_3 = np.array([3.0, 3.2, 3.4, 3.6, 3.8])
m3_3M_refined = {}
for m in ["M3_fumagalli_aniso", "M3b_fumagalli_iso"]:
    pis, convs = [], []
    for h in hs_m3_3:
        r = solve_vpb_aniso(float(h), 3.0, model=m, eps_w=4.0, bc="CC", sigma_e_nm2=-0.250,
                            n_z=int(round(h / 0.005)), n_k=96, k_max=160.0, width_nm=0.05,
                            tol_scf=1e-11, mix=0.10, max_iter=900)
        pis.append(r["Pi_tot"]); convs.append(r["converged"])
    pis_arr = np.array(pis)
    f5 = float(fit_window_lambda(hs_m3_3, pis_arr, 3.0, 3.8) / lD3)
    iv = float((0.2 / np.log(pis_arr[3] / pis_arr[4])) / lD3)
    m3_3M_refined[m] = {
        "h_nm": hs_m3_3.tolist(), "Pi_tot": pis, "all_converged": bool(all(convs)),
        "fit_3p0_3p8_over_lD": f5, "iv_3p6_3p8_over_lD": iv,
    }
    print(f"  3.0 M (dz=0.005,km=160) {m:20s}: conv={all(convs)}, fit(3.0-3.8)={f5:.5f}, iv(3.6-3.8)={iv:.5f}")
a3r, b3r = m3_3M_refined["M3_fumagalli_aniso"], m3_3M_refined["M3b_fumagalli_iso"]
m3_3M_refined["rel_diff_3p0_3p8_pct"] = abs(a3r["fit_3p0_3p8_over_lD"] - b3r["fit_3p0_3p8_over_lD"]) / b3r["fit_3p0_3p8_over_lD"] * 100.0
m3_3M_refined["rel_diff_3p6_3p8_pct"] = abs(a3r["iv_3p6_3p8_over_lD"] - b3r["iv_3p6_3p8_over_lD"]) / b3r["iv_3p6_3p8_over_lD"] * 100.0

out["m3_4M_refined"] = m3_4M_refined
out["m3_3M_refined"] = m3_3M_refined

with open(os.path.join(DATA_DIR, "convergence_extra.json"), "w") as f:
    json.dump(out, f, indent=2)
print("wrote data/convergence_extra.json")
