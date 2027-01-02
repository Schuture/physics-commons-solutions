"""Master reproducible runner for PC-007939:
Effect of dielectric anisotropy of confined aqueous electrolytes on
force-derived screening lengths.

Run (1 CPU core/thread):
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
    python3 run_all.py

Outputs compact JSON/CSV tables in data/.
"""

from __future__ import annotations
import csv
import json
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(HERE, "data")
os.makedirs(DATA_DIR, exist_ok=True)
sys.path.insert(0, HERE)

from dielectric_models import (
    BETA, E_CHARGE, EPS_W, MOLAR_TO_NM3, SALT_PARAMS, aniso_born_energy_kbt,
    aniso_born_ratio, bjerrum_nm, debye_nm, eps_bulk_gp, eps_perp_eff_emt,
    profile_factory,
)
from pb1d_solver import fit_window_lambda, scan_pb1d, solve_pb1d
from vpb_aniso_solver import (
    _exact_aniso_slab_fluctuation_pressure, scan_vpb_aniso, solve_vpb_aniso,
)
from aniso_correlations import (
    aniso_bjerrum_KA_nm3, bjerrum_free_fraction, run_correlation_suite,
    solve_msa_leading_pole,
)


def _clean(obj):
    if isinstance(obj, dict):
        return {k: _clean(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [_clean(v) for v in obj]
    if isinstance(obj, (np.floating, float)):
        return None if not np.isfinite(obj) else float(obj)
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, np.ndarray):
        return _clean(obj.tolist())
    return obj


def _write_json(name: str, data: dict) -> None:
    path = os.path.join(DATA_DIR, name)
    with open(path, "w") as f:
        json.dump(_clean(data), f, indent=2)
    print(f"  wrote {path}")


def _write_csv(name: str, rows: list[dict]) -> None:
    if not rows:
        return
    path = os.path.join(DATA_DIR, name)
    keys = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if (isinstance(v, float) and not np.isfinite(v)) else v) for k, v in r.items()})
    print(f"  wrote {path}")


def run_part1_pb1d() -> dict:
    print("\n[1/4] 1D mean-field PB sweep (exact eps_par invariance, local profiles, naive EMT, uniform aniso)...")
    t0 = time.time()

    # Exact thermodynamic verification Pi_mid vs -d(Omega/A)/dh (and naive EMT artifact!)
    thermo_checks = []
    dh = 1e-4
    for bc in ["CC", "CP"]:
        for m in ["M0_bulk", "M1_graphene_smooth", "M1c_silica", "M2p_md_osc_pos", "M3_fumagalli_aniso", "M4_naive_eff_graph"]:
            h = 3.0
            r0 = solve_pb1d(h, 0.1, model=m, bc=bc, tol=1e-10)
            rp = solve_pb1d(h + dh, 0.1, model=m, bc=bc, tol=1e-10)
            rm = solve_pb1d(h - dh, 0.1, model=m, bc=bc, tol=1e-10)
            Pi_fd = -(rp["omega_kbt_nm2"] - rm["omega_kbt_nm2"]) / (2.0 * dh)
            rel = abs(r0["Pi_kbt_nm3"] - Pi_fd) / max(1e-30, abs(r0["Pi_kbt_nm3"]))
            thermo_checks.append({
                "bc": bc, "model": m, "h_nm": h, "c_M": 0.1,
                "Pi_mid": r0["Pi_kbt_nm3"], "Pi_from_minus_dOmega_dh": Pi_fd,
                "rel_diff": rel,
            })
        # Also linear Sturm-Liouville check for negative-lobe M2_md_osc!
        h = 3.0
        r0 = solve_pb1d(h, 0.1, model="M2_md_osc", bc=bc, tol=1e-10, linear=True)
        rp = solve_pb1d(h + dh, 0.1, model="M2_md_osc", bc=bc, tol=1e-10, linear=True)
        rm = solve_pb1d(h - dh, 0.1, model="M2_md_osc", bc=bc, tol=1e-10, linear=True)
        Pi_fd = -(rp["omega_kbt_nm2"] - rm["omega_kbt_nm2"]) / (2.0 * dh)
        rel = abs(r0["Pi_kbt_nm3"] - Pi_fd) / max(1e-30, abs(r0["Pi_kbt_nm3"]))
        thermo_checks.append({
            "bc": bc, "model": "M2_md_osc_linear", "h_nm": h, "c_M": 0.1,
            "Pi_mid": r0["Pi_kbt_nm3"], "Pi_from_minus_dOmega_dh": Pi_fd,
            "rel_diff": rel,
        })

    # Exact verification of the electrostrictive / self-energy identity for naive eps_eff(h):
    #   -d(Omega/A)/dh = Pi_mid + (eps0/2 * int_{-h/2}^{h/2} E^2 dz) * d(eps_eff)/dh
    # and comparison against the isolated single-wall Gouy-Chapman self-energy derivative!
    m4_electrostrictive_checks = []
    lB_vac = bjerrum_nm(1.0)
    for c_M, sig in [(0.1, -0.088), (3.0, -0.250)]:
        eb = eps_bulk_gp(c_M, "NaCl")
        lD = debye_nm(c_M, eb)
        n_nm3 = c_M * MOLAR_TO_NM3
        h = 3.0
        for bc in ["CC", "CP"]:
            for m, dS in [("M4_naive_eff_graph", 0.150), ("M4_naive_eff_fuma", 0.338)]:
                r0 = solve_pb1d(h, c_M, model=m, bc=bc, sigma_e_nm2=sig, phi0_mV=-50.0, n_init=401, tol=1e-10)
                rp = solve_pb1d(h + dh, c_M, model=m, bc=bc, sigma_e_nm2=sig, phi0_mV=-50.0, n_init=401, tol=1e-10)
                rm = solve_pb1d(h - dh, c_M, model=m, bc=bc, sigma_e_nm2=sig, phi0_mV=-50.0, n_init=401, tol=1e-10)
                Pi_fd = -(rp["omega_kbt_nm2"] - rm["omega_kbt_nm2"]) / (2.0 * dh)
                a = dS * (eb - 1.0)
                eeff = eps_perp_eff_emt(h, dS, eb)
                dln_eps_dh = 2.0 * a / (h * (h + 2.0 * a))
                e_int_full = 2.0 * float(np.trapezoid((1.0 / eeff) * r0["dhat"]**2 / (8.0 * np.pi * lB_vac), r0["z"]))
                Pi_elec = e_int_full * dln_eps_dh
                Pi_sum = r0["Pi_kbt_nm3"] + Pi_elec
                lD_eff = lD * np.sqrt(eeff / eb)
                if bc == "CC":
                    sh = 2.0 * np.pi * lB_vac * abs(sig) * lD_eff / eeff
                    ch_m1 = np.sqrt(1.0 + sh**2) - 1.0
                else:
                    yw = abs(BETA * E_CHARGE * (-50.0e-3))
                    ch_m1 = np.cosh(0.5 * yw) - 1.0
                Pi_gc_single = 8.0 * n_nm3 * lD_eff * ch_m1 * dln_eps_dh
                m4_electrostrictive_checks.append({
                    "c_M": c_M, "bc": bc, "model": m, "h_nm": h,
                    "Pi_mid": r0["Pi_kbt_nm3"], "Pi_elec": Pi_elec,
                    "Pi_mid_plus_elec": Pi_sum, "Pi_from_minus_dOmega_dh": Pi_fd,
                    "Pi_GC_single_wall_self": Pi_gc_single,
                    "rel_err_identity": abs(Pi_sum - Pi_fd) / abs(Pi_fd),
                    "rel_diff_GC_single": abs(Pi_gc_single - Pi_fd) / abs(Pi_fd),
                })

    # Exact eps_parallel invariance check in 1D PB
    r_a = solve_pb1d(3.0, 0.1, model="M5_uniform_aniso", custom_eps_perp=20.0, custom_eps_par=77.38)
    r_b = solve_pb1d(3.0, 0.1, model="M5_uniform_aniso", custom_eps_perp=20.0, custom_eps_par=5.0)
    r_c = solve_pb1d(3.0, 0.1, model="M5_uniform_aniso", custom_eps_perp=20.0, custom_eps_par=200.0)
    epar_inv_diff = max(abs(r_a["Pi_kbt_nm3"] - r_b["Pi_kbt_nm3"]),
                        abs(r_a["Pi_kbt_nm3"] - r_c["Pi_kbt_nm3"]))

    # Main concentration x model sweep
    cases = [
        # (c_M, h_grid, sigma, fixed_eps)
        (0.01, np.linspace(1.6, 20.0, 93), -0.088, None),
        (0.10, np.linspace(1.6, 14.0, 63), -0.088, None),
        (0.30, np.linspace(1.6, 10.0, 85), -0.088, None),
        (1.00, np.linspace(1.6, 7.0, 55),  -0.088, None),
        (2.00, np.linspace(1.6, 5.5, 40),  -0.088, None),
        (3.00, np.linspace(1.6, 6.2, 47),  -0.250, None),
        (4.00, np.linspace(1.6, 4.0, 49),  -0.250, None),
        # Fixed eps_b = 78.54 controls at 1 M and 3 M
        (1.00, np.linspace(1.6, 7.0, 55),  -0.088, 78.54),
        (3.00, np.linspace(1.6, 6.2, 47),  -0.250, 78.54),
    ]
    models = [
        ("M0_bulk", None, None),
        ("M1_graphene_smooth", None, None),
        ("M1c_silica", None, None),
        ("M1d_hydrophilic", None, None),
        ("M2p_md_osc_pos", None, None),
        ("M2_md_osc_linear", None, None),
        ("M3_fumagalli_aniso", None, None),
        ("M3_fumagalli_noexcl", 0.125, None),  # ions penetrate Fumagalli layer!
        ("M4_naive_eff_graph", None, None),
        ("M4_naive_eff_fuma", None, None),
        ("M5_uniform_aniso_20", None, 20.0),
        ("M5_uniform_aniso_4", None, 4.0),
    ]
    summary_rows = []
    # Also store detailed h-curves for c=0.1 M and c=1.0 M (for reproducibility & plots)
    detailed_curves = {}

    for c_M, h_g, sig, feps in cases:
        print(f"  PB1D c={c_M:.2f} M (eps={'GP' if feps is None else feps})...")
        eb = eps_bulk_gp(c_M, "NaCl", fixed_eps=feps)
        lD = debye_nm(c_M, eb)
        bcs = ["CC", "CP"] if (feps is None and c_M in (0.01, 0.1, 1.0, 3.0)) else ["CC"]
        for bc in bcs:
            for mlabel, excl_ov, ez_ov in models:
                lin_flag = False
                if mlabel == "M3_fumagalli_noexcl":
                    mname = "M3_fumagalli_aniso"
                elif mlabel == "M2_md_osc_linear":
                    mname = "M2_md_osc"
                    lin_flag = True
                elif mlabel.startswith("M5_uniform_aniso_"):
                    mname = "M5_uniform_aniso"
                else:
                    mname = mlabel
                sc = scan_pb1d(
                    h_g, c_M, model=mname, bc=bc,
                    sigma_e_nm2=sig, phi0_mV=-50.0,
                    ion_excl_nm=excl_ov, eps_b=eb,
                    custom_eps_perp=ez_ov, tol=1e-9, linear=lin_flag,
                )
                Pi = sc["Pi_kbt_nm3"]
                Pi_om = sc["Pi_from_omega"]
                lam = sc["lambda_app_nm"]
                lam_om = sc["lambda_omega_nm"]
                lamF = sc["lambda_F_nm"]
                def _at(h0, arr):
                    return float(np.interp(h0, h_g, arr)) if h_g[0] <= h0 <= h_g[-1] else float("nan")
                row = {
                    "c_M": c_M, "fixed_eps": feps if feps is not None else "GP",
                    "eps_b": round(eb, 3), "lambda_D_nm": round(lD, 5),
                    "bc": bc, "sigma_e_nm2": sig, "model": mlabel,
                    "Pi_at_2nm": _at(2.0, Pi), "Pi_at_4nm": _at(4.0, Pi),
                    "Pi_om_at_2nm": _at(2.0, Pi_om), "Pi_om_at_4nm": _at(4.0, Pi_om),
                    "lam_over_lD_2nm": _at(2.0, lam) / lD,
                    "lam_over_lD_3nm": _at(3.0, lam) / lD,
                    "lam_over_lD_4nm": _at(4.0, lam) / lD,
                    "lam_over_lD_6nm": _at(6.0, lam) / lD,
                    "lam_over_lD_10nm": _at(10.0, lam) / lD,
                    "lam_om_over_lD_2nm": _at(2.0, lam_om) / lD,
                    "lam_om_over_lD_4nm": _at(4.0, lam_om) / lD,
                    "lam_om_over_lD_6nm": _at(6.0, lam_om) / lD,
                    "lamF_over_lD_4nm": _at(4.0, lamF) / lD,
                    "fit_2_4_over_lD": fit_window_lambda(h_g, Pi, 2.0, 4.0) / lD,
                    "fit_2_6_over_lD": fit_window_lambda(h_g, Pi, 2.0, 6.0) / lD,
                    "fit_om_2_6_over_lD": fit_window_lambda(h_g, Pi_om, 2.0, 6.0) / lD,
                    "fit_3_8_over_lD": fit_window_lambda(h_g, Pi, 3.0, 8.0) / lD,
                    "fit_5_12_over_lD": fit_window_lambda(h_g, Pi, 5.0, 12.0) / lD,
                    "fit_10_20_over_lD": fit_window_lambda(h_g, Pi, 10.0, 20.0) / lD,
                    "fitF_2_6_over_lD": fit_window_lambda(h_g, sc["F_over_R_kbt_nm2"], 2.0, 6.0) / lD,
                }
                summary_rows.append(row)
                if feps is None and c_M in (0.1, 1.0) and bc == "CC" and mlabel in (
                    "M0_bulk", "M1_graphene_smooth", "M2p_md_osc_pos", "M2_md_osc_linear", "M3_fumagalli_aniso",
                    "M4_naive_eff_graph", "M4_naive_eff_fuma", "M5_uniform_aniso_20", "M5_uniform_aniso_4",
                ):
                    detailed_curves[f"c{c_M}_{mlabel}"] = {
                        "h_nm": h_g[::2], "Pi_kbt_nm3": Pi[::2],
                        "lam_over_lD": (lam / lD)[::2], "lamF_over_lD": (lamF / lD)[::2],
                    }

    # Naive EMT comparison: (i) non-thermodynamic plug-in exp(-h/lD_eff(h)) / midplane pressure
    # vs (ii) exact thermodynamic grand-potential derivative -d(Omega/A)/dh (algebraic self-energy tail!).
    naive_emt_rows = []
    h_emt_grid = np.linspace(1.4, 21.0, 99)
    lB_vac_nm = bjerrum_nm(1.0)
    for c_M, sig in [(0.01, -0.088), (0.1, -0.088), (1.0, -0.088), (3.0, -0.250)]:
        eb = eps_bulk_gp(c_M, "NaCl")
        lD = debye_nm(c_M, eb)
        n_r = c_M * MOLAR_TO_NM3
        # Exact isolated single-wall grand potential per unit area at h -> inf (eps_eff -> eb)
        s_inf = 2.0 * np.pi * lB_vac_nm * abs(sig) * lD / eb
        yw_inf_cc = 2.0 * np.arcsinh(s_inf)
        om_inf_cc = 8.0 * n_r * lD * (yw_inf_cc * np.sinh(0.5 * yw_inf_cc) - 2.0 * (np.cosh(0.5 * yw_inf_cc) - 1.0))
        yw_inf_cp = abs(-50.0e-3 * E_CHARGE * BETA)
        om_inf_cp = -16.0 * n_r * lD * (np.cosh(0.5 * yw_inf_cp) - 1.0)
        for label, mname, dS in [
            ("graphene_0.15nm", "M4_naive_eff_graph", 0.150),
            ("fumagalli_0.338nm", "M4_naive_eff_fuma", 0.338),
        ]:
            sc_cc = scan_pb1d(h_emt_grid, c_M, model=mname, bc="CC", sigma_e_nm2=sig, tol=1e-10)
            sc_cp = scan_pb1d(h_emt_grid, c_M, model=mname, bc="CP", phi0_mV=-50.0, tol=1e-10)
            f_om_cc = np.maximum(sc_cc["omega_kbt_nm2"] - om_inf_cc, 1e-300)
            f_om_cp = np.maximum(sc_cp["omega_kbt_nm2"] - om_inf_cp, 1e-300)
            lam_f_om_cc_arr = -1.0 / np.gradient(np.log(f_om_cc), h_emt_grid)
            lam_f_om_cp_arr = -1.0 / np.gradient(np.log(f_om_cp), h_emt_grid)
            for h in [2.0, 3.0, 4.0, 5.0, 6.0, 10.0, 20.0]:
                eeff = eps_perp_eff_emt(h, dS, eb)
                a = dS * (eb - 1.0)
                lam_exp_only = lD * np.sqrt(h * (h + 2.0 * a)) / (h + a)
                lam_cc = 1.0 / (1.0 / lam_exp_only + 2.0 * a / (h * (h + 2.0 * a)))
                lam_cp = 1.0 / (1.0 / lam_exp_only - 2.0 * a / (h * (h + 2.0 * a)))
                lam_om_cc = float(np.interp(h, h_emt_grid, sc_cc["lambda_omega_nm"]))
                lam_om_cp = float(np.interp(h, h_emt_grid, sc_cp["lambda_omega_nm"]))
                lam_f_om_cc = float(np.interp(h, h_emt_grid, lam_f_om_cc_arr))
                lam_f_om_cp = float(np.interp(h, h_emt_grid, lam_f_om_cp_arr))
                naive_emt_rows.append({
                    "c_M": c_M, "eps_b": round(eb, 3), "lambda_D_nm": round(lD, 5),
                    "dead_layer": label, "h_nm": h, "eps_eff_h": round(eeff, 3),
                    "lD_eff_over_lD": np.sqrt(eeff / eb),
                    "lam_app_exp_only_over_lD": lam_exp_only / lD,
                    "lam_app_CC_over_lD": lam_cc / lD,
                    "lam_app_CP_over_lD": lam_cp / lD,
                    "lam_om_CC_over_lD": lam_om_cc / lD,
                    "lam_om_CC_nm": lam_om_cc,
                    "lam_om_CP_over_lD": lam_om_cp / lD,
                    "lam_om_CP_nm": lam_om_cp,
                    "lam_F_om_CC_nm": lam_f_om_cc,
                    "lam_F_om_CP_nm": lam_f_om_cp,
                })

    out = {
        "epar_invariance_max_abs_diff": float(epar_inv_diff),
        "thermo_checks": thermo_checks,
        "m4_electrostrictive_checks": m4_electrostrictive_checks,
        "summary_rows": summary_rows,
        "naive_emt_analytic": naive_emt_rows,
        "detailed_curves": detailed_curves,
    }
    _write_json("pb1d_summary.json", out)
    _write_csv("pb1d_summary.csv", summary_rows)
    print(f"  done in {time.time()-t0:.1f}s ({len(summary_rows)} sweeps)")
    return out


def run_part2_vpb() -> dict:
    print("\n[2/4] 3D anisotropic one-loop VPB sweep (eps_parallel enters via k_parallel, images, Born, fluctuations)...")
    t0 = time.time()

    # Analytic benchmarks
    def li3(x):
        ns = np.arange(1, 500)
        return float(np.sum(x**ns / ns**3))

    benchmarks = []
    for ew in [4.0, np.inf]:
        gam = -1.0 if np.isinf(ew) else (78.54 - ew) / (78.54 + ew)
        Pi_ex = -li3(gam**2) / (8.0 * np.pi * 2.0**3)
        r = solve_vpb_aniso(2.0, 1e-8, model="M0_bulk", eps_w=ew, eps_b=78.54, sigma_e_nm2=0.0,
                            n_z=None, dz_target=0.02, n_k=72, k_max=40.0,
                            include_born=False, include_dh_excess=False)
        benchmarks.append({
            "test": f"Lifshitz_vdW_ew_{ew}", "exact": Pi_ex, "computed": r["Pi_fl"],
            "rel_err": abs(r["Pi_fl"] - Pi_ex) / abs(Pi_ex),
        })
    # Unscreened midplane image self-energy
    gam = (78.54 - 4.0) / (78.54 + 4.0)
    u_ex = (bjerrum_nm(78.54) / 10.0) * (-np.log(1.0 - gam))
    r_im = solve_vpb_aniso(10.0, 1e-8, model="M0_bulk", eps_w=4.0, eps_b=78.54, sigma_e_nm2=0.0,
                           n_z=None, dz_target=0.025, n_k=96, k_max=40.0,
                           include_born=False, include_dh_excess=False)
    benchmarks.append({
        "test": "Midplane_image_h10_ew4", "exact": u_ex, "computed": r_im["u_img_mid"],
        "rel_err": abs(r_im["u_img_mid"] - u_ex) / abs(u_ex),
    })

    # Main VPB sweep isolating eps_par(z), eps_perp(z), and wall contrast eps_w
    vpb_configs = [
        # (c_M, h_grid, sigma, eps_w_list, models)
        (0.10, np.linspace(2.0, 9.0, 11), -0.088, [4.0, None, np.inf],
         [("M0_bulk", 0.125, None, None),
          ("M1_graphene_smooth", None, None, None),
          ("M1b_graphene_iso_dead", None, None, None),
          ("M1c_silica", None, None, None),
          ("M3_fumagalli_aniso", None, None, None),
          ("M3b_fumagalli_iso", None, None, None)]),
        (0.30, np.linspace(1.6, 5.6, 9), -0.088, [4.0, None],
         [("M0_bulk", 0.125, None, None),
          ("M1_graphene_smooth", None, None, None),
          ("M1b_graphene_iso_dead", None, None, None),
          ("M3_fumagalli_aniso", None, None, None),
          ("M3b_fumagalli_iso", None, None, None)]),
        (1.00, np.linspace(1.6, 4.3, 10), -0.088, [4.0, None],
         [("M0_bulk", 0.125, None, None),
          ("M1_graphene_smooth", None, None, None),
          ("M1b_graphene_iso_dead", None, None, None),
          ("M3_fumagalli_aniso", None, None, None),
          ("M3b_fumagalli_iso", None, None, None),
          ("M5_aniso_ez20", 0.0, 20.0, None),
          ("M5_aniso_ez4", 0.0, 4.0, None),
          ("M5_iso_e20", 0.0, 20.0, 20.0)]),
        (3.00, np.arange(1.0, 3.81, 0.2), -0.250, [4.0, None],
         [("M0_bulk", 0.125, None, None),
          ("M1_graphene_smooth", None, None, None),
          ("M1b_graphene_iso_dead", None, None, None),
          ("M3_fumagalli_aniso", None, None, None),
          ("M3b_fumagalli_iso", None, None, None),
          ("M5_aniso_ez20", 0.0, 20.0, None),
          ("M5_aniso_ez4", 0.0, 4.0, None)]),
        (4.00, np.arange(1.0, 3.81, 0.2), -0.250, [4.0, None],
         [("M0_bulk", 0.125, None, None),
          ("M1_graphene_smooth", None, None, None),
          ("M1b_graphene_iso_dead", None, None, None),
          ("M3_fumagalli_aniso", None, None, None),
          ("M3b_fumagalli_iso", None, None, None)]),
    ]

    vpb_rows = []
    vpb_curves = {}
    high_salt_aligned_vpb = {}
    for c_M, h_g, sig, ews, models in vpb_configs:
        eb = eps_bulk_gp(c_M, "NaCl")
        lD = debye_nm(c_M, eb)
        kD = 1.0 / lD
        k_max_c = max(80.0, 12.0 * kD) if c_M >= 3.0 else max(40.0, 10.0 * kD)
        dz_c = 0.02 if c_M <= 0.3 else (0.01 if c_M >= 3.0 else 0.015)
        for ew_raw in ews:
            ew = eb if ew_raw is None else ew_raw
            ew_label = "matched" if ew_raw is None else ("inf" if np.isinf(ew_raw) else str(ew_raw))
            for mlabel, excl_ov, ez_ov, ep_ov in models:
                # Skip redundant matched-wall combos where eps_w=eps_b turns off only external contrast
                if ew_raw is None and mlabel not in ("M0_bulk", "M1_graphene_smooth", "M3_fumagalli_aniso"):
                    continue
                if ew_raw is not None and np.isinf(ew_raw) and mlabel not in ("M0_bulk", "M1_graphene_smooth", "M1b_graphene_iso_dead"):
                    continue
                if mlabel.startswith("M3_fumagalli_noexcl"):
                    mname = "M3_fumagalli_aniso"
                elif mlabel.startswith("M3b_fumagalli_iso_noexcl"):
                    mname = "M3b_fumagalli_iso"
                elif mlabel.startswith("M5_"):
                    mname = "M5_uniform_aniso"
                else:
                    mname = mlabel

                # Use physical h-grid for Fumagalli at 3-4 M (2*h_i = 1.42 nm, so start at 1.8 nm)
                # and avoid double-precision floor beyond 3.0-3.4 nm for M0/M1/M1b at 3-4 M.
                h_use = h_g.copy()
                if c_M >= 3.0:
                    if mlabel.startswith("M3"):
                        h_use = np.arange(1.8, 3.81, 0.2)
                    elif mlabel == "M0_bulk":
                        h_use = np.arange(1.0, 3.01, 0.2)
                    elif mlabel == "M1_graphene_smooth":
                        h_use = np.arange(1.0, 3.61, 0.2)
                    elif mlabel == "M1b_graphene_iso_dead":
                        h_use = np.arange(1.0, 3.81, 0.2) if c_M == 3.0 else np.arange(1.0, 3.41, 0.2)
                    elif mlabel.startswith("M5_"):
                        h_use = np.linspace(1.0, 2.8, 10)

                if c_M >= 3.0 and not mlabel.startswith("M5_"):
                    # Exact aligned constant-dz = 0.01 nm sweep with tight tol_scf = 1e-11
                    Pis_mf, Pis_fl, Pis_tot, Umids, Cpairs, Ymids, Convs = [], [], [], [], [], [], []
                    for hv in h_use:
                        r = solve_vpb_aniso(
                            float(hv), c_M, model=mname, eps_w=ew, bc="CC", sigma_e_nm2=sig,
                            n_z=int(round(hv / 0.01)), n_k=72, k_max=k_max_c,
                            width_nm=0.05, ion_excl_nm=excl_ov,
                            custom_eps_perp=ez_ov, custom_eps_par=ep_ov,
                            max_iter=900, mix=0.10, tol_scf=1e-11,
                        )
                        Pis_mf.append(r["Pi_mf"]); Pis_fl.append(r["Pi_fl"]); Pis_tot.append(r["Pi_tot"])
                        Umids.append(r["u_mid"]); Cpairs.append(r["c_pair_avg_M"]); Ymids.append(r["y_mid"])
                        Convs.append(r["converged"])
                    from scipy.interpolate import CubicSpline
                    Pi_tot_arr = np.array(Pis_tot)
                    vp = np.isfinite(Pi_tot_arr) & (Pi_tot_arr > 1e-280)
                    lam_tot_arr = np.full_like(h_use, np.nan)
                    if np.sum(vp) >= 4:
                        cs = CubicSpline(h_use[vp], np.log(Pi_tot_arr[vp]))
                        lam_tot_arr[vp] = -1.0 / cs(h_use[vp], 1)
                    sc = {
                        "h_nm": h_use, "c_M": c_M, "eps_b": eb, "lambda_D_nm": lD,
                        "Pi_mf": np.array(Pis_mf), "Pi_fl": np.array(Pis_fl),
                        "Pi_tot": Pi_tot_arr, "u_mid": np.array(Umids),
                        "y_mid": np.array(Ymids), "c_pair_avg_M": np.array(Cpairs),
                        "lambda_tot_nm": lam_tot_arr, "all_converged": bool(all(Convs)),
                    }
                    # Save full interval details for 3-4 M localized profiles
                    pos_ivs, neg_ivs = [], []
                    for i in range(len(h_use) - 1):
                        if Pi_tot_arr[i] > 0 and Pi_tot_arr[i + 1] > 0:
                            li = ((h_use[i + 1] - h_use[i]) / np.log(Pi_tot_arr[i] / Pi_tot_arr[i + 1])) / lD
                            pos_ivs.append({"h_lo": round(float(h_use[i]), 2), "h_hi": round(float(h_use[i + 1]), 2), "lam_over_lD": float(li)})
                        elif Pi_tot_arr[i] < 0 and Pi_tot_arr[i + 1] < 0:
                            li = ((h_use[i + 1] - h_use[i]) / np.log(abs(Pi_tot_arr[i]) / abs(Pi_tot_arr[i + 1]))) / lD
                            neg_ivs.append({"h_lo": round(float(h_use[i]), 2), "h_hi": round(float(h_use[i + 1]), 2), "abs_lam_over_lD": float(li)})
                    entry = {
                        "h_nm": h_use, "Pi_tot": Pi_tot_arr, "Pi_fl": np.array(Pis_fl),
                        "y_mid": np.array(Ymids), "all_converged": bool(all(Convs)),
                        "pos_intervals": pos_ivs, "neg_intervals": neg_ivs,
                    }
                    if mlabel.startswith("M3"):
                        entry["fit_3p2_3p8_over_lD"] = fit_window_lambda(h_use, Pi_tot_arr, 3.2 - 1e-9, 3.8 + 1e-9) / lD
                        entry["fit_3p4_3p8_over_lD"] = fit_window_lambda(h_use, Pi_tot_arr, 3.4 - 1e-9, 3.8 + 1e-9) / lD
                    high_salt_aligned_vpb[f"c{c_M}_ew{ew_label}_{mlabel}"] = entry
                else:
                    sc = scan_vpb_aniso(
                        h_use, c_M, model=mname, eps_w=ew, bc="CC", sigma_e_nm2=sig,
                        n_z=None, dz_target=dz_c, n_k=72, k_max=k_max_c,
                        width_nm=0.05, ion_excl_nm=excl_ov,
                        custom_eps_perp=ez_ov, custom_eps_par=ep_ov,
                        max_iter=220, mix=0.15 if ("M5" in mlabel or "M3b" in mlabel) else (0.25 if "M3" in mlabel else 0.35),
                    )
                # For uniform M5 models, subtract the h->inf slit-bulk osmotic pressure
                # Pi_inf (relative to the isotropic eps_b reservoir) to obtain net disjoining pressure!
                Pi_for_fit = sc["Pi_tot"].copy()
                pi_inf_sub = 0.0
                if mname == "M5_uniform_aniso":
                    r_inf = solve_vpb_aniso(float(max(h_use[-1] * 3.0, 8.0)), c_M, model=mname,
                                            eps_w=ew, bc="CC", sigma_e_nm2=0.0,
                                            n_z=None, dz_target=max(dz_c, 0.04), n_k=48, k_max=k_max_c,
                                            custom_eps_perp=ez_ov, custom_eps_par=ep_ov,
                                            include_fluct_pressure=False, max_iter=150, mix=0.25)
                    pi_inf_sub = r_inf["Pi_tot"]
                    Pi_for_fit = sc["Pi_tot"] - pi_inf_sub
                # Reference PB pressure at mid-h for enhancement ratio
                h_ref = float(h_use[len(h_use) // 2])
                rp_ref = solve_pb1d(h_ref, c_M, model="M0_bulk", bc="CC", sigma_e_nm2=sig)
                Pi_ref_vpb = float(np.interp(h_ref, h_use, Pi_for_fit))
                # Fit window lambda over entire positive window (or core window)
                h_lo, h_hi = float(h_use[1]), float(h_use[-2])
                lam_fit_all = fit_window_lambda(h_use, Pi_for_fit, h_lo, h_hi)
                far_lo = 0.5 * (h_use[0] + h_use[-1])
                if c_M >= 3.0 and mlabel.startswith("M3"):
                    far_lo = 3.0 if c_M == 3.0 else 3.2
                elif c_M >= 3.0 and mlabel == "M1b_graphene_iso_dead":
                    far_lo = 2.8 if c_M == 3.0 else 2.8
                # Small boundary tolerance (1e-9) avoids IEEE-754 exclusion of arange endpoints
                # such as 3.1999999999999997 < 3.2 in the 4 M M3/M3b 3.2-3.8 nm four-point fit.
                lam_fit_far = fit_window_lambda(h_use, Pi_for_fit, far_lo - 1e-9, float(h_use[-1]) + 1e-9)
                # Also fit attractive (negative) branch for localized profiles if >=3 negative points exist
                neg_mask = np.isfinite(Pi_for_fit) & (Pi_for_fit < -1e-280)
                lam_fit_neg = float("nan")
                if mname != "M5_uniform_aniso" and np.sum(neg_mask) >= 3:
                    hn = h_use[neg_mask]
                    pn = np.abs(Pi_for_fit[neg_mask])
                    if len(hn) >= 4:
                        cand = fit_window_lambda(hn, pn, float(hn[1]), float(hn[-2]))
                    else:
                        cand = fit_window_lambda(hn, pn, float(hn[0]), float(hn[-1]))
                    if np.isfinite(cand) and cand > 0.0:
                        lam_fit_neg = cand
                if mname == "M5_uniform_aniso":
                    from scipy.interpolate import CubicSpline
                    vp = np.isfinite(Pi_for_fit) & (Pi_for_fit > 1e-280)
                    lam_t = np.full_like(h_use, np.nan)
                    if np.sum(vp) >= 4:
                        cs = CubicSpline(h_use[vp], np.log(Pi_for_fit[vp]))
                        lam_t[vp] = -1.0 / cs(h_use[vp], 1)
                else:
                    lam_t = sc["lambda_tot_nm"]
                def _at(h0):
                    return float(np.interp(h0, h_use, lam_t)) if h_use[0] <= h0 <= h_use[-1] else float("nan")
                row = {
                    "c_M": c_M, "eps_b": round(eb, 3), "lambda_D_nm": round(lD, 5),
                    "eps_w": ew_label, "sigma_e_nm2": sig, "model": mlabel,
                    "h_range": f"{h_use[0]:.1f}-{h_use[-1]:.1f}",
                    "Pi_tot_over_PB_mid": Pi_ref_vpb / rp_ref["Pi_kbt_nm3"] if rp_ref["Pi_kbt_nm3"] > 0 else float("nan"),
                    "c_pair_over_cr_first": float(sc["c_pair_avg_M"][0] / c_M),
                    "c_pair_over_cr_mid": float(sc["c_pair_avg_M"][len(h_use)//2] / c_M),
                    "fit_all_over_lD": lam_fit_all / lD,
                    "fit_far_over_lD": lam_fit_far / lD,
                    "fit_neg_over_lD": lam_fit_neg / lD,
                    "lam_tot_over_lD_2nm": _at(2.0) / lD,
                    "lam_tot_over_lD_3nm": _at(3.0) / lD,
                    "lam_tot_over_lD_5nm": _at(5.0) / lD,
                    "lam_tot_over_lD_8nm": _at(8.0) / lD,
                    "all_converged": sc["all_converged"],
                }
                vpb_rows.append(row)
                print(f"  VPB c={c_M:.2f} ew={ew_label:7s} {mlabel:24s}: fit_far/lD={row['fit_far_over_lD']:.4f}, "
                      f"fit_neg/lD={row['fit_neg_over_lD']:.4f}, Pi/PB={row['Pi_tot_over_PB_mid']:.3f}, conv={sc['all_converged']}")
                if c_M in (0.10, 1.00, 3.00, 4.00) and ew_label == "4.0":
                    vpb_curves[f"c{c_M}_ew4_{mlabel}"] = {
                        "h_nm": h_use, "Pi_mf": sc["Pi_mf"], "Pi_fl": sc["Pi_fl"],
                        "Pi_tot": sc["Pi_tot"], "u_mid": sc["u_mid"],
                        "c_pair_over_cr": sc["c_pair_avg_M"] / c_M,
                        "lam_tot_over_lD": sc["lambda_tot_nm"] / lD,
                    }

    # Control: VPB at c=0.3 M and 3.0 M WITHOUT Born term for M5_aniso_ez4 to isolate Born vs image!
    # Also test exact 1-loop (eps_par = 10 vs 78.54 vs 200 at fixed eps_perp = 20) to quantify eps_par effect!
    epar_ablation = []
    for c_M in [0.1, 1.0]:
        eb = eps_bulk_gp(c_M, "NaCl")
        lD = debye_nm(c_M, eb)
        h_g = np.linspace(2.0, 7.0, 8) if c_M == 0.1 else np.linspace(1.6, 4.0, 7)
        for ep in [4.0, 20.0, eb, 160.0]:
            sc = scan_vpb_aniso(h_g, c_M, model="M5_uniform_aniso", eps_w=4.0, sigma_e_nm2=-0.088,
                                n_z=None, dz_target=0.02 if c_M == 0.1 else 0.015,
                                n_k=72, k_max=max(40.0, 10.0 / lD),
                                custom_eps_perp=20.0, custom_eps_par=ep, ion_excl_nm=0.0,
                                max_iter=150, mix=0.25)
            r_inf = solve_vpb_aniso(float(max(h_g[-1] * 2.5, 8.0)), c_M, model="M5_uniform_aniso",
                                    eps_w=4.0, sigma_e_nm2=0.0, n_z=None, dz_target=0.04,
                                    n_k=48, k_max=max(40.0, 10.0 / lD),
                                    custom_eps_perp=20.0, custom_eps_par=ep, ion_excl_nm=0.0,
                                    include_fluct_pressure=False, max_iter=150, mix=0.25)
            Pnet = sc["Pi_tot"] - r_inf["Pi_tot"]
            epar_ablation.append({
                "c_M": c_M, "eps_perp": 20.0, "eps_par": round(ep, 2),
                "u_born_kbt": float(aniso_born_energy_kbt(ep, 20.0, eb, 0.5 * SALT_PARAMS["NaCl"]["dB_nm"])),
                "Pi_inf_kbt_nm3": r_inf["Pi_tot"],
                "fit_all_over_lD": fit_window_lambda(h_g, Pnet, float(h_g[1]), float(h_g[-2])) / lD,
                "fit_far_over_lD": fit_window_lambda(h_g, Pnet, float(h_g[len(h_g)//2]), float(h_g[-1])) / lD,
                "Pi_net_at_mid": float(Pnet[len(h_g)//2]),
                "c_pair_over_cr_mid": float(sc["c_pair_avg_M"][len(h_g)//2] / c_M),
            })

    # Exact Wang (2010) variational stress-tensor verification (-dOmega_VPB/dh vs Pi_tot)!
    # Check c=0.1 M, ew=4.0, M0_bulk at sigma=0 (no Born, no du_dh) for exact cancellation of O(gamma e^{-kD h})!
    from vpb_aniso_solver import _solve_tridiag_green_and_logdet, _k_quadrature_grid, _transfer_reflection_half_slit
    from dielectric_models import MOLAR_TO_NM3
    def _wang_F(h_v):
        c_t = 0.1; eb_t = eps_bulk_gp(c_t, "NaCl"); kD_t = 1.0 / debye_nm(c_t, eb_t)
        lB_v = bjerrum_nm(1.0); n_t = c_t * MOLAR_TO_NM3; kv2_b = eb_t * kD_t**2
        nz_t = int(round(h_v / 0.02)); dz_t = h_v / nz_t; ep_f = np.full(nz_t + 1, eb_t)
        ks_t, ws_t = _k_quadrature_grid(3.0, kD_t, 40.0, 72)
        b_f = eb_t / dz_t; db_b = eb_t * ks_t**2 + kv2_b
        g_b = 1.0 / np.sqrt(4.0 * eb_t * db_b + (db_b * dz_t)**2)
        a_f = 2.0 * b_f + db_b * dz_t
        lnp_b = np.log(0.5 * (a_f + np.sqrt(a_f**2 - 4.0 * b_f**2)))
        u = np.zeros(nz_t)
        for _ in range(100):
            kv2 = kv2_b * np.exp(-u); g_ex = np.zeros(nz_t)
            for kv, wv, gb in zip(ks_t, ws_t, g_b):
                gd, _ = _solve_tridiag_green_and_logdet(dz_t, ep_f, eb_t * kv**2 + kv2, kv, 4.0)
                g_ex += wv * kv * (gd - gb)
            un = lB_v * g_ex
            if np.max(np.abs(un - u)) < 1e-11: u = un; break
            u = 0.4 * u + 0.6 * un
        kv2 = kv2_b * np.exp(-u); c_tot = 2.0 * n_t * np.exp(-u)
        om_mf = -dz_t * np.sum(c_tot - 2.0 * n_t); om_tr = 0.0; pfl = 0.0
        for kv, wv, gb, lpb in zip(ks_t, ws_t, g_b, lnp_b):
            db = eb_t * kv**2 + kv2
            gd, ld = _solve_tridiag_green_and_logdet(dz_t, ep_f, db, kv, 4.0)
            om_tr += wv * kv * (ld - nz_t * lpb - dz_t * np.sum(kv2 * gd - kv2_b * gb)) / (4.0 * np.pi)
            R0, qe = _transfer_reflection_half_slit(dz_t, ep_f, db, kv, 4.0)
            pfl -= wv * kv * qe * (R0**2 / (1.0 - R0**2)) / (2.0 * np.pi)
        m0, m1 = nz_t // 2 - 1, nz_t // 2
        cm = 0.5 * (c_tot[m0] + c_tot[m1]); um = 0.5 * (u[m0] + u[m1]); kvm = 0.5 * (kv2[m0] + kv2[m1])
        db_m = eb_t * ks_t**2 + kvm; gm_l = 1.0 / np.sqrt(4.0 * eb_t * db_m + (db_m * dz_t)**2)
        a_m = 2.0 * b_f + db_m * dz_t; lnp_m = np.log(0.5 * (a_m + np.sqrt(a_m**2 - 4.0 * b_f**2)))
        ptc = -np.sum(ws_t * ks_t * ((lnp_m - lnp_b) / dz_t - (kvm * gm_l - kv2_b * g_b))) / (4.0 * np.pi)
        um_l = um - lB_v * np.sum(ws_t * ks_t * (gm_l - g_b))
        return om_mf + om_tr, cm - 2.0 * n_t, cm * um_l, ptc, pfl
    _, pmf, pdc, ptc, pfl = _wang_F(3.0)
    Fp, *_ = _wang_F(3.04); Fm, *_ = _wang_F(2.96)
    Pi_fd_w = -(Fp - Fm) / 0.08
    Pi_sum_w = pmf + pdc + ptc + pfl
    benchmarks.append({
        "test": "Wang2010_variational_stress_sigma0_h3_c0p1",
        "exact_minus_dF_dh": Pi_fd_w, "computed_midplane_stress": Pi_sum_w,
        "Pi_mf_old": pmf + pfl, "rel_err": abs(Pi_sum_w - Pi_fd_w) / abs(Pi_fd_w),
    })

    # Clean born-only (du_dh=False) comparison for M3_fumagalli_aniso vs iso without ion exclusion (c=0.1 M),
    # extended to h = 2..12 nm to separate the 4-8 nm sign-reversal transient (12.5% diff) from the far field!
    noexcl_born_comp = []
    hs_ne = np.array([2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0, 12.0])
    for mname in ["M3_fumagalli_aniso", "M3b_fumagalli_iso"]:
        sc = scan_vpb_aniso(hs_ne, 0.10, model=mname, eps_w=4.0,
                            sigma_e_nm2=-0.088, dz_target=0.02, n_k=72, width_nm=0.05,
                            ion_excl_nm=0.125, include_dh_excess=False, max_iter=150, mix=0.25)
        lD_ne = sc["lambda_D_nm"]
        ivs = []
        for i in range(len(hs_ne) - 1):
            if sc["Pi_tot"][i] > 0 and sc["Pi_tot"][i + 1] > 0:
                li = ((hs_ne[i + 1] - hs_ne[i]) / np.log(sc["Pi_tot"][i] / sc["Pi_tot"][i + 1])) / lD_ne
                ivs.append({"h_lo": float(hs_ne[i]), "h_hi": float(hs_ne[i + 1]), "lam_over_lD": float(li)})
        noexcl_born_comp.append({
            "model": mname, "h_nm": sc["h_nm"], "Pi_tot": sc["Pi_tot"],
            "c_pair_over_cr": sc["c_pair_avg_M"] / 0.10,
            "fit_4_8_over_lD": fit_window_lambda(sc["h_nm"], sc["Pi_tot"], 4.0, 8.0) / lD_ne,
            "fit_6_10_over_lD": fit_window_lambda(sc["h_nm"], sc["Pi_tot"], 6.0, 10.0) / lD_ne,
            "fit_8_12_over_lD": fit_window_lambda(sc["h_nm"], sc["Pi_tot"], 8.0, 12.0) / lD_ne,
            "fit_far_over_lD": fit_window_lambda(sc["h_nm"], sc["Pi_tot"], 4.0, 8.0) / lD_ne,
            "intervals": ivs,
            "all_converged": sc["all_converged"],
        })

    out = {"benchmarks": benchmarks, "vpb_rows": vpb_rows,
           "high_salt_aligned_vpb": high_salt_aligned_vpb,
           "epar_ablation": epar_ablation, "noexcl_born_comp": noexcl_born_comp,
           "vpb_curves": vpb_curves}
    _write_json("vpb_aniso_summary.json", out)
    _write_csv("vpb_aniso_summary.csv", vpb_rows)
    print(f"  done in {time.time()-t0:.1f}s ({len(vpb_rows)} VPB sweeps)")
    return out


def run_part3_correlations() -> dict:
    print("\n[3/4] Anisotropic ionic-correlation, MSA, BSK, nonlocal, and Bjerrum-pairing suite...")
    t0 = time.time()
    nacl = run_correlation_suite("NaCl")

    # Add screened-Bjerrum sensitivity check + multi-salt (KCl, NaI, KI) check!
    screened_bj = []
    for c_M in [1.0, 2.0, 3.0, 4.0]:
        eb = eps_bulk_gp(c_M, "NaCl")
        lD = debye_nm(c_M, eb)
        a_nm = SALT_PARAMS["NaCl"]["d_nm"]
        aB_nm = 0.5 * SALT_PARAMS["NaCl"]["dB_nm"]
        lB_vac = bjerrum_nm(1.0)
        for ez in [eb, 20.0, 4.0]:
            dmu = float(aniso_born_energy_kbt(eb, ez, eb, aB_nm))
            c_in = c_M * np.exp(-dmu)
            lB_eff = lB_vac / np.sqrt(eb * ez)
            alpha = np.sqrt(eb / ez)
            k_tilde = (1.0 / lD) * np.sqrt((eb / eb) * (c_in / c_M))  # = kD * sqrt(c_in/c_M)
            # Screened Bjerrum integral over u=cos(theta) in [0,1], r in [a, r_c(u)] where
            # (lB_eff/(g*r))*exp(-k_tilde*g*r) = 2
            us, wu = np.polynomial.legendre.leggauss(96)
            u = 0.5 * (us + 1.0); w_u = 0.5 * wu
            g = np.sqrt((1.0 - u**2) + (alpha**2) * u**2)
            # Simple Gauss-Legendre in r from a to min(r_c_bare, 2.0 nm) keeping integrand where beta*|u|>=2
            rs_ref, wr_ref = np.polynomial.legendre.leggauss(128)
            KA_scr = 0.0
            for ui, wi, gi in zip(u, w_u, g):
                rc_bare = 0.5 * lB_eff / gi
                if rc_bare <= a_nm:
                    continue
                r = 0.5 * (rc_bare - a_nm) * (rs_ref + 1.0) + a_nm
                wr = 0.5 * (rc_bare - a_nm) * wr_ref
                arg = (lB_eff / (gi * r)) * np.exp(-k_tilde * gi * r)
                mask = arg >= 2.0
                if np.any(mask):
                    KA_scr += wi * np.sum(wr[mask] * (r[mask]**2) * np.exp(np.minimum(arg[mask], 500.0)))
            KA_scr *= 4.0 * np.pi
            KA_scr_M = KA_scr * 0.602214076
            af_scr = bjerrum_free_fraction(c_in, KA_scr_M)
            bj_bare = aniso_bjerrum_KA_nm3(eb, ez, a_nm)
            af_bare = bjerrum_free_fraction(c_in, bj_bare["KA_M_inv"])
            # Also compute self-consistent screened Bjerrum with free-ion k_tilde = kD*sqrt(alpha_f*c_in/c_r)
            af_sc = af_scr
            KA_sc_M = KA_scr_M
            for _ in range(100):
                k_t_sc = (1.0 / lD) * np.sqrt(af_sc * c_in / c_M)
                KA_sc_tmp = 0.0
                for ui, wi, gi in zip(u, w_u, g):
                    rc_bare = 0.5 * lB_eff / gi
                    if rc_bare <= a_nm:
                        continue
                    r = 0.5 * (rc_bare - a_nm) * (rs_ref + 1.0) + a_nm
                    wr = 0.5 * (rc_bare - a_nm) * wr_ref
                    arg = (lB_eff / (gi * r)) * np.exp(-k_t_sc * gi * r)
                    mask = arg >= 2.0
                    if np.any(mask):
                        KA_sc_tmp += wi * np.sum(wr[mask] * (r[mask]**2) * np.exp(np.minimum(arg[mask], 500.0)))
                KA_sc_M = KA_sc_tmp * 4.0 * np.pi * 0.602214076
                af_new = bjerrum_free_fraction(c_in, KA_sc_M)
                if abs(af_new - af_sc) < 1e-10:
                    af_sc = af_new
                    break
                af_sc = 0.5 * af_sc + 0.5 * af_new
            lD_perp_B = lD * np.sqrt((ez / eb) * (c_M / c_in))
            screened_bj.append({
                "c_M": c_M, "eps_b": round(eb, 2), "eps_perp": round(ez, 2),
                "KA_bare_M_inv": bj_bare["KA_M_inv"], "KA_scr_M_inv": KA_scr_M,
                "KA_scr_sc_M_inv": KA_sc_M,
                "alpha_free_bare": af_bare, "alpha_free_scr": af_scr, "alpha_free_scr_sc": af_sc,
                "lD_bj_bare_over_lD": (lD_perp_B / np.sqrt(af_bare)) / lD,
                "lD_bj_bare_nm": float(lD_perp_B / np.sqrt(af_bare)),
                "lD_bj_scr_over_lD": (lD_perp_B / np.sqrt(af_scr)) / lD,
                "lD_bj_scr_nm": float(lD_perp_B / np.sqrt(af_scr)),
                "lD_bj_scr_sc_over_lD": (lD_perp_B / np.sqrt(af_sc)) / lD,
                "lD_bj_scr_sc_nm": float(lD_perp_B / np.sqrt(af_sc)),
            })

    # Salt specificity at c=3.0 M across NaCl, KCl, NaI, KI (Table 1 of arXiv:2612.14999)
    salt_comp = []
    for s in ["NaCl", "KCl", "NaI", "KI"]:
        eb = eps_bulk_gp(3.0, s)
        lD = debye_nm(3.0, eb)
        a_nm = SALT_PARAMS[s]["d_nm"]
        aB_nm = 0.5 * SALT_PARAMS[s]["dB_nm"]
        for ez in [eb, 20.0, 4.0]:
            dmu = float(aniso_born_energy_kbt(eb, ez, eb, aB_nm))
            c_in = 3.0 * np.exp(-dmu)
            lD_B = lD * np.sqrt((ez / eb) * (3.0 / c_in))
            _, y_noB = solve_msa_leading_pole(a_nm / (lD * np.sqrt(ez / eb)))
            _, y_B = solve_msa_leading_pole(a_nm / lD_B)
            salt_comp.append({
                "salt": s, "c_M": 3.0, "d_nm": a_nm, "aB_nm": aB_nm,
                "eps_b": round(eb, 2), "eps_perp": round(ez, 2), "lD_bulk_nm": lD,
                "beta_dmu_born": dmu, "lD_perp_B_over_lD": lD_B / lD,
                "MSA_noB_over_lD": (a_nm / y_noB) / lD,
                "MSA_B_over_lD": (a_nm / y_B) / lD,
            })

    out = {"NaCl": nacl, "screened_bjerrum": screened_bj, "salt_specificity_3M": salt_comp}
    _write_json("aniso_correlations.json", out)
    _write_csv("aniso_correlations_grid.csv", nacl["grid"])
    print(f"  done in {time.time()-t0:.1f}s")
    return out


def run_part4_convergence() -> dict:
    print("\n[4/4] Convergence tables (running one resolution beyond relied-on)...")
    t0 = time.time()

    # 4a. 1D PB tolerance / mesh & smoothing width convergence (c=0.1 M, M1_graphene_smooth, h=2.0..8.0 nm)
    pb_tol_conv = []
    h_pb = np.linspace(2.0, 8.0, 31)
    for n_init, tol in [(101, 1e-6), (201, 1e-8), (401, 1e-9), (801, 1e-11)]:
        sc = scan_pb1d(h_pb, 0.1, model="M1_graphene_smooth", bc="CC", n_init=n_init, tol=tol)
        lD = sc["lambda_D_nm"]
        pb_tol_conv.append({
            "n_init": n_init, "tol": tol, "max_nodes": sc["max_nodes"],
            "Pi_2nm": float(np.interp(2.0, h_pb, sc["Pi_kbt_nm3"])),
            "Pi_4nm": float(np.interp(4.0, h_pb, sc["Pi_kbt_nm3"])),
            "lam_over_lD_4nm": float(np.interp(4.0, h_pb, sc["lambda_app_nm"]) / lD),
            "lamF_over_lD_4nm": float(np.interp(4.0, h_pb, sc["lambda_F_nm"]) / lD),
        })

    # 4b. 1D PB smoothing width convergence -> exact step M1_graphene_step
    pb_width_conv = []
    for w in [0.06, 0.03, 0.015, 0.005, 1e-4]:
        m = "M1_graphene_step" if w < 1e-3 else "M1_graphene_smooth"
        r = solve_pb1d(3.0, 0.1, model=m, bc="CC", width_nm=w, tol=1e-10)
        pb_width_conv.append({"width_nm": w, "Pi_3nm": r["Pi_kbt_nm3"], "y_mid": r["y_mid"], "y_wall": r["y_wall"]})

    # 4c. 1D PB Derjaguin upper-cutoff h_max convergence (c=0.1 M, h=3.0 nm)
    derj_conv = []
    for h_max in [6.0, 8.0, 10.0, 14.0, 20.0]:
        hg = np.linspace(1.6, h_max, int(round((h_max - 1.6) / 0.2)) + 1)
        sc = scan_pb1d(hg, 0.1, model="M1_graphene_smooth", bc="CC", tol=1e-9)
        lD = sc["lambda_D_nm"]
        derj_conv.append({
            "h_max_nm": h_max,
            "F_over_R_3nm": float(np.interp(3.0, hg, sc["F_over_R_kbt_nm2"])),
            "lamF_over_lD_3nm": float(np.interp(3.0, hg, sc["lambda_F_nm"]) / lD),
        })

    # 4d. 3D VPB spatial grid dz_target convergence (beyond relied-on 0.02 nm -> 0.01 nm and 0.008 nm!)
    vpb_dz_conv = []
    for dz_t in [0.05, 0.025, 0.02, 0.0125, 0.008]:
        r = solve_vpb_aniso(3.0, 0.1, model="M1_graphene_smooth", eps_w=4.0, sigma_e_nm2=-0.088,
                            n_z=None, dz_target=dz_t, n_k=72, k_max=40.0, width_nm=0.05, tol_scf=1e-6)
        r6 = solve_vpb_aniso(6.0, 0.1, model="M1_graphene_smooth", eps_w=4.0, sigma_e_nm2=-0.088,
                             n_z=None, dz_target=dz_t, n_k=72, k_max=40.0, width_nm=0.05, tol_scf=1e-6)
        vpb_dz_conv.append({
            "dz_target_nm": dz_t,
            "n_z_3nm": int(round(3.0 / dz_t)),
            "Pi_tot_3nm": r["Pi_tot"], "Pi_fl_3nm": r["Pi_fl"], "u_img_mid_3nm": r["u_img_mid"],
            "Pi_tot_6nm": r6["Pi_tot"], "u_img_mid_6nm": r6["u_img_mid"],
            "eff_lam_3_6_over_lD": (3.0 / np.log(r["Pi_tot"] / r6["Pi_tot"])) / r["lambda_D_nm"],
        })

    # 4e. 3D VPB k-quadrature (n_k) and cutoff (k_max) convergence (beyond relied-on n_k=72, k_max=40!)
    vpb_k_conv = []
    for nk in [36, 54, 72, 108, 144]:
        r = solve_vpb_aniso(3.0, 0.1, model="M1_graphene_smooth", eps_w=4.0, sigma_e_nm2=-0.088,
                            n_z=None, dz_target=0.02, n_k=nk, k_max=40.0, width_nm=0.05, tol_scf=1e-6)
        vpb_k_conv.append({"n_k": nk, "k_max": 40.0, "Pi_tot_3nm": r["Pi_tot"], "Pi_fl_3nm": r["Pi_fl"], "u_img_mid_3nm": r["u_img_mid"]})

    vpb_kmax_conv = []
    for km in [15.0, 25.0, 40.0, 60.0, 80.0, 120.0]:
        r = solve_vpb_aniso(3.0, 0.1, model="M1_graphene_smooth", eps_w=4.0, sigma_e_nm2=-0.088,
                            n_z=None, dz_target=0.02, n_k=96, k_max=km, width_nm=0.05, tol_scf=1e-6)
        vpb_kmax_conv.append({"k_max": km, "Pi_tot_3nm": r["Pi_tot"], "Pi_fl_3nm": r["Pi_fl"], "u_img_mid_3nm": r["u_img_mid"]})

    # 4f. 3D VPB high-concentration (c=3.0 M & 4.0 M) dz & k_max convergence (beyond relied-on dz=0.01, k_max=100!)
    vpb_3M_conv = []
    for dz_t, km in [(0.02, 50.0), (0.015, 70.0), (0.01, 100.0), (0.005, 160.0)]:
        r = solve_vpb_aniso(1.8, 3.0, model="M1_graphene_smooth", eps_w=4.0, sigma_e_nm2=-0.250,
                            n_z=int(round(1.8 / dz_t)), n_k=96, k_max=km, width_nm=0.05,
                            tol_scf=1e-10, max_iter=1200, mix=0.10)
        vpb_3M_conv.append({"dz_nm": dz_t, "k_max": km, "Pi_tot_1p8nm": r["Pi_tot"], "Pi_fl_1p8nm": r["Pi_fl"],
                            "u_img_mid_1p8nm": r["u_img_mid"], "iters": r["iters"], "converged": r["converged"]})

    vpb_highsalt_m3_conv = []
    for c_t in [3.0, 4.0]:
        eb_t = eps_bulk_gp(c_t, "NaCl"); lD_t = debye_nm(c_t, eb_t)
        for dz_t, km in [(0.02, 60.0), (0.01, 100.0), (0.005, 160.0)]:
            r1 = solve_vpb_aniso(3.2, c_t, model="M3_fumagalli_aniso", eps_w=4.0, sigma_e_nm2=-0.250,
                                 n_z=int(round(3.2 / dz_t)), n_k=96, k_max=km, width_nm=0.05,
                                 tol_scf=1e-10, max_iter=800, mix=0.10)
            r2 = solve_vpb_aniso(3.6, c_t, model="M3_fumagalli_aniso", eps_w=4.0, sigma_e_nm2=-0.250,
                                 n_z=int(round(3.6 / dz_t)), n_k=96, k_max=km, width_nm=0.05,
                                 tol_scf=1e-10, max_iter=800, mix=0.10)
            eff_l = (0.4 / np.log(r1["Pi_tot"] / r2["Pi_tot"])) / lD_t
            vpb_highsalt_m3_conv.append({
                "c_M": c_t, "dz_nm": dz_t, "k_max": km,
                "Pi_3p2": r1["Pi_tot"], "Pi_3p6": r2["Pi_tot"],
                "eff_lam_3p2_3p6_over_lD": float(eff_l),
                "converged": bool(r1["converged"] and r2["converged"]),
            })

    # 4g. 3D VPB SCF tolerance convergence
    vpb_scf_conv = []
    for ts in [1e-4, 1e-6, 1e-8, 1e-10]:
        r = solve_vpb_aniso(3.0, 0.1, model="M1_graphene_smooth", eps_w=4.0, sigma_e_nm2=-0.088,
                            n_z=None, dz_target=0.02, n_k=72, k_max=40.0, width_nm=0.05, tol_scf=ts, max_iter=120)
        vpb_scf_conv.append({"tol_scf": ts, "iters": r["iters"], "Pi_tot_3nm": r["Pi_tot"], "u_img_mid_3nm": r["u_img_mid"], "converged": r["converged"]})

    # 4h. Anisotropic Bjerrum quadrature convergence
    bj_conv = []
    eb3 = eps_bulk_gp(3.0, "NaCl")
    for nq in [32, 64, 128, 256]:
        bj = aniso_bjerrum_KA_nm3(eb3, 4.0, 0.249, n_theta=nq, n_r=nq)
        bj_conv.append({"n_theta": nq, "n_r": nq, "KA_M_inv": bj["KA_M_inv"]})

    # 4i. Exact anisotropic Born formula vs 256-pt Fourier integral check
    born_check = []
    for ez in [78.54, 40.0, 20.0, 10.0, 4.0, 2.0]:
        f_ana = float(aniso_born_ratio(78.54, ez, 78.54))
        us, ws = np.polynomial.legendre.leggauss(256)
        u = 0.5 * (us + 1.0); w = 0.5 * ws
        f_num = float(np.sum(w * 78.54 / (78.54 * (1.0 - u**2) + ez * u**2)))
        born_check.append({"eps_par": 78.54, "eps_perp": ez, "f_analytic": f_ana, "f_fourier_256": f_num, "abs_diff": abs(f_ana - f_num)})

    out = {
        "pb_tol_conv": pb_tol_conv,
        "pb_width_conv": pb_width_conv,
        "derj_conv": derj_conv,
        "vpb_dz_conv": vpb_dz_conv,
        "vpb_k_conv": vpb_k_conv,
        "vpb_kmax_conv": vpb_kmax_conv,
        "vpb_3M_conv": vpb_3M_conv,
        "vpb_highsalt_m3_conv": vpb_highsalt_m3_conv,
        "vpb_scf_conv": vpb_scf_conv,
        "bj_conv": bj_conv,
        "born_check": born_check,
    }
    _write_json("convergence.json", out)
    print(f"  done in {time.time()-t0:.1f}s")
    return out


if __name__ == "__main__":
    t_all = time.time()
    args = set(sys.argv[1:])
    if not args or "--pb1d" in args:
        run_part1_pb1d()
    if "--skip-pb1d" in args or not args or "--corr" in args:
        if "--only-vpb" not in args and "--only-conv" not in args:
            run_part3_correlations()
    if "--skip-pb1d" in args or not args or "--only-vpb" in args:
        if "--only-corr" not in args and "--only-conv" not in args:
            run_part2_vpb()
    if "--skip-pb1d" in args or not args or "--only-conv" in args:
        if "--only-corr" not in args and "--only-vpb" not in args:
            run_part4_convergence()
    print(f"\nALL DONE in {time.time()-t_all:.1f}s.")
