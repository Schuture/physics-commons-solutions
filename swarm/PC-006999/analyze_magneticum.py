"""Quantitative comparison of first-principles E-CGMSE against published
Magneticum hydrodynamical simulation CDM void profiles (Schuster et al. 2025,
arXiv:2509.07092; WMAP7 cosmology).

Data source: https://github.com/nicosmo/void_profile_analysis
  - Fig5_midres_cdm_voids.csv (Box0, L=2688 Mpc/h, VIDE/ZOBOV watershed voids)
  - Fig13_ultra_hr.csv (Box4, L=48 Mpc/h, fixed z_min=0.07 voids tracked to z=5.34)

IMPORTANT CAVEAT: Magneticum voids are watershed (VIDE/ZOBOV) voids, NOT
spherical-underdensity (SU) voids. Therefore we run two clearly labeled tests:
  Test A: Exact nonlinear N_s-shell evolution operator on fixed Box4 voids
          (z = 2.79 -> 0.07, initialized directly from the published z=2.79
          profile with zero free parameters), compared against linear growth.
  Test B: Core-threshold-matched E-CGMSE (matching the observed enclosed
          contrast Delta_m(<r_core) at r_core = 0.6*R_eff — the steepest interior
          spherical underdensity — with zero radial shape parameters!) vs
          Magneticum Box0 midres CDM watershed profiles across R and z.
"""
from __future__ import annotations

import csv
import json
import os
import sys
import numpy as np

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, SCRIPT_DIR)

from cosmology import FlatLCDM
from spherical_model import delta_E_to_delta_L_exact, evolve_shells_batch, make_shell_grid
from cgmse_theory import predict_t2_spherical_baseline
from ellipsoidal_cgmse import predict_ellipsoidal_eulerian, predict_ellipsoidal_lagrangian

OUT_DIR = os.path.join(SCRIPT_DIR, "data")
os.makedirs(OUT_DIR, exist_ok=True)
LOCAL_MAG_DIR = os.path.join(OUT_DIR, "magneticum")


def _mag_path(name: str) -> str:
    return os.path.join(LOCAL_MAG_DIR, name)


def _rlist(x):
    return [round(float(v), 5) if np.isfinite(v) else None for v in x]


def rmse(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    m = np.isfinite(a) & np.isfinite(b)
    return float(np.sqrt(np.mean((a[m] - b[m]) ** 2))) if np.any(m) else float("nan")


def main():
    cosmo = FlatLCDM.from_name("wmap7")
    out = dict(
        cosmology="WMAP7 (Om=0.272, Ol=0.728, Ob=0.0456, h=0.704, s8=0.809, ns=0.963)",
        source="Schuster et al. 2025, arXiv:2509.07092 (github.com/nicosmo/void_profile_analysis)",
        caveat="Magneticum uses VIDE/ZOBOV watershed voids, not spherical-underdensity (SU) voids.",
    )

    # --- Test A: Fixed-void evolution in Box4 ultra-hr (Fig13_ultra_hr.csv) ---
    f13 = _mag_path("Fig13_ultra_hr.csv")
    if os.path.exists(f13):
        rows = list(csv.DictReader(open(f13)))
        # Test evolving from z_start=2.79 (mildly linear!) -> z_end=0.07 across all 4 quartiles
        test_a = {}
        z_start, z_end = 2.79, 0.07
        a_s, a_e = 1.0 / (1.0 + z_start), 1.0 / (1.0 + z_end)
        D_s, D_e = cosmo.growth_D(a_s), cosmo.growth_D(a_e)
        for br in ["[0.0, 0.25]", "[0.25, 0.5]", "[0.5, 0.75]", "[0.75, 1.0]"]:
            sub_s = [r for r in rows if r["bin range"] == br and r["redshift"] == f"{z_start:.2f}"]
            sub_e = [r for r in rows if r["bin range"] == br and r["redshift"] == f"{z_end:.2f}"]
            if not sub_s or not sub_e:
                continue
            u_s = np.array([float(r["x_data"]) for r in sub_s])
            d_s = np.array([float(r["y_data"]) for r in sub_s])
            u_e = np.array([float(r["x_data"]) for r in sub_e])
            d_e = np.array([float(r["y_data"]) for r in sub_e])
            e_e = np.array([float(r["y_error"]) for r in sub_e])
            # Filter finite & limit to u <= 3.0
            m = (u_s <= 3.0) & np.isfinite(d_s) & np.isfinite(d_e)
            u_s, d_s, d_e, e_e = u_s[m], d_s[m], d_e[m], e_e[m]
            # Build enclosed contrast at z_start (in dimensionless radius u)
            du = u_s[1] - u_s[0]
            edges_u = np.concatenate([[0.0], u_s + 0.5 * du])
            # Convert measured nonlinear Delta_E(<u, z_start) to exact linear Delta_L(<u, z=0)
            Delta_s = np.cumsum(d_s * np.diff(edges_u ** 3)) / (edges_u[1:] ** 3)
            # Clip unphysical tiny fluctuation <= -0.95
            Delta_s_c = np.clip(Delta_s, -0.95, 5.0)
            dL_z0_u = np.array([delta_E_to_delta_L_exact(cosmo, float(v), a_end=a_s)[0] for v in Delta_s_c])
            # Evolve with exact N_s-shell LambdaCDM solver from a_init=0.01 -> a_end (z=0.07)!
            q, dm3 = make_shell_grid(float(edges_u[-1]) * 1.15, 250, spacing="linear")
            dL_q = np.interp(q, edges_u[1:], dL_z0_u)
            dm_nl = np.zeros(len(u_s)); Dm_nl = np.zeros(len(u_s)); vr_nl = np.zeros(len(u_s))
            xf = np.empty((1, 250)); vf = np.empty((1, 250))
            evolve_shells_batch(
                q, dm3, dL_q[None, :], cosmo.Omega_m, cosmo.Omega_L,
                cosmo.growth_D(1e-2), cosmo.growth_f(1e-2),
                np.log(1e-2), np.log(a_e), 200, 0.05, edges_u, dm_nl, Dm_nl, vr_nl, xf, vf,
            )
            # Compare against naive linear growth scaling d_s * (D_e / D_s)
            d_lin = d_s * (D_e / D_s)
            # Compare on u in [0.2, 2.5] (avoid tiny-volume central Poisson bin and box boundary)
            fit_m = (u_s >= 0.2) & (u_s <= 2.5)
            test_a[br] = dict(
                z_start=z_start, z_end=z_end,
                n_voids=int(float(sub_e[0]["void count"])),
                u=_rlist(u_s),
                d_z_start=_rlist(d_s),
                d_z_end_mag=_rlist(d_e),
                err_z_end=_rlist(e_e),
                d_pred_nshell=_rlist(dm_nl),
                d_pred_linear=_rlist(d_lin),
                rmse_nshell_02_25=round(rmse(dm_nl[fit_m], d_e[fit_m]), 4),
                rmse_linear_02_25=round(rmse(d_lin[fit_m], d_e[fit_m]), 4),
                rmse_nshell_all=round(rmse(dm_nl, d_e), 4),
                rmse_linear_all=round(rmse(d_lin, d_e), 4),
            )
            print(f"  [Test A] Box4 {br}: RMSE(N-shell)={test_a[br]['rmse_nshell_02_25']:.4f} vs RMSE(linear)={test_a[br]['rmse_linear_02_25']:.4f} (u=0.2..2.5)")
        out["test_a_box4_evolution"] = test_a

    # --- Test B: Box0 midres CDM watershed voids (Fig5_midres_cdm_voids.csv) ---
    f5 = _mag_path("Fig5_midres_cdm_voids.csv")
    if os.path.exists(f5):
        rows = list(csv.DictReader(open(f5)))
        test_b = {}
        cases = [
            ("0.00", "[15.0, 20.0]", 17.5),
            ("0.00", "[20.0, 25.0]", 22.5),
            ("0.00", "[25.0, 30.0]", 27.5),
            ("0.00", "[30.0, 35.0]", 32.5),
            ("0.90", "[20.0, 25.0]", 22.5),
            ("1.98", "[20.0, 25.0]", 22.5),
        ]
        # Box0 cell/effective resolution: L=2688, N=4536 -> mean sep ~0.59 Mpc/h (use small R_g=1.0 Mpc/h)
        R_g_mag = 1.0
        for zstr, br, Rv_eff in cases:
            zv = float(zstr)
            sub = [r for r in rows if r["redshift"] == zstr and r["bin range"] == br]
            if not sub:
                continue
            u = np.array([float(r["scaled radius"]) for r in sub])
            d_mag = np.array([float(r["profile values"]) for r in sub])
            err_mag = np.array([float(r["profile errors"]) for r in sub])
            du = float(u[1] - u[0])
            edges = np.concatenate([[0.0], u + 0.5 * du])  # exact [0.0, 0.1, ..., 5.0] for Box0!
            # Enclosed contrast Delta(<u) of the watershed void profile
            Delta_mag = np.cumsum(d_mag * np.diff(edges ** 3)) / (edges[1:] ** 3)
            # Match at the core-edge SU radius r_core = 0.6 * R_eff (NOT fitted to shape;
            # single threshold definition mapping watershed R_eff -> spherical core radius!)
            i_core = 5  # edges[6] = 0.6 * R_eff
            r_core = 0.6 * Rv_eff
            dv_core = float(Delta_mag[i_core])
            # Predict zero-free-parameter T2 baseline and E-CGMSE at (z, R_v = r_core, delta_v = dv_core)
            t2 = predict_t2_spherical_baseline(
                cosmo, zv, r_core, dv_core, R_g=R_g_mag,
                n_shells=128, q_max_fac=10.0,
                r_edges_override=edges * Rv_eff, smooth_mass_shells=True, seed=7,
            )
            t7 = predict_ellipsoidal_lagrangian(
                cosmo, zv, r_core, dv_core, R_g=R_g_mag,
                n_shells=128, q_max_fac=10.0, n_mc=2000, n_steps=60, n_dirs=32,
                r_edges_override=edges * Rv_eff, seed=7,
            )
            t8 = predict_ellipsoidal_eulerian(
                cosmo, zv, r_core, dv_core, R_g=R_g_mag,
                n_shells=128, q_max_fac=10.0, r_max_f_fac=6.0, n_mc=12000, n_steps=50, n_dirs=32,
                n_rbins=25, r_max_fac=8.333333, seed=7,
            )
            # Interpolate T8 from u_t8 = r/r_core onto u_mag = r/R_eff
            t8_interp = np.interp(u / 0.6, t8["u_mid"], t8["delta_t8"])
            t8_d2_interp = np.interp(u / 0.6, t8["u_mid"], t8["delta_t8_d2"])
            t8_add_interp = np.interp(u / 0.6, t8["u_mid"], t8["delta_t8_add"])
            key = f"z={zstr}_R={br}"
            test_b[key] = dict(
                z=zv, bin_range=br, Rv_eff=Rv_eff, n_voids=int(float(sub[0]["void count"])),
                r_core_matched=round(r_core, 2), dv_core_matched=round(dv_core, 4),
                Delta_at_Reff=round(float(Delta_mag[9]), 4),
                u=_rlist(u), d_mag=_rlist(d_mag), err_mag=_rlist(err_mag),
                T2_ss=_rlist(t2["delta_t2"]), T2_d2_ss=_rlist(t2["delta_t2_d2_mult"]), T2_d2_add_ss=_rlist(t2["delta_t2_d2_add"]),
                T7_ecgmse=_rlist(t7["delta_t7"]), T7_d2_ecgmse=_rlist(t7["delta_t7_d2"]), T7_d2_add_ecgmse=_rlist(t7["delta_t7_add"]),
                T8_ecgmse=_rlist(t8_interp), T8_d2_ecgmse=_rlist(t8_d2_interp), T8_d2_add_ecgmse=_rlist(t8_add_interp),
                T8_ess=round(t8["ess_selected"], 1), T8_frac_rhi=round(t8["frac_near_rhi"], 4),
                min_add={
                    "T2_d2_add": round(float(np.min(t2["delta_t2_d2_add"])), 4),
                    "T7_d2_add": round(float(np.min(t7["delta_t7_add"])), 4),
                    "T8_d2_add": round(float(np.min(t8_add_interp)), 4),
                },
                rmse_T2=round(rmse(t2["delta_t2"], d_mag), 4),
                rmse_T2_d2=round(rmse(t2["delta_t2_d2_mult"], d_mag), 4),
                rmse_T2_d2_add=round(rmse(t2["delta_t2_d2_add"], d_mag), 4),
                rmse_T7=round(rmse(t7["delta_t7"], d_mag), 4),
                rmse_T7_d2=round(rmse(t7["delta_t7_d2"], d_mag), 4),
                rmse_T7_d2_add=round(rmse(t7["delta_t7_add"], d_mag), 4),
                rmse_T8=round(rmse(t8_interp, d_mag), 4),
                rmse_T8_d2=round(rmse(t8_d2_interp, d_mag), 4),
                rmse_T8_d2_add=round(rmse(t8_add_interp, d_mag), 4),
                peak_mag=round(float(np.max(d_mag)), 4),
                peak_u_mag=round(float(u[np.argmax(d_mag)]), 2),
                peak_T7=round(float(np.max(t7["delta_t7"])), 4),
                peak_T7_d2=round(float(np.max(t7["delta_t7_d2"])), 4),
                peak_u_T7_d2=round(float(u[np.argmax(t7["delta_t7_d2"])]), 2),
                peak_T8=round(float(np.max(t8_interp)), 4),
                peak_T8_d2=round(float(np.max(t8_d2_interp)), 4),
            )
            print(f"  [Test B] Box0 {key} (r_c={r_core:.1f}, dv_c={dv_core:.3f}, N={test_b[key]['n_voids']}): RMSE T2={test_b[key]['rmse_T2']:.4f}, T7={test_b[key]['rmse_T7']:.4f}, T7+d2(m/a)={test_b[key]['rmse_T7_d2']:.4f}/{test_b[key]['rmse_T7_d2_add']:.4f}, T8={test_b[key]['rmse_T8']:.4f}, T8+d2(m/a)={test_b[key]['rmse_T8_d2']:.4f}/{test_b[key]['rmse_T8_d2_add']:.4f}")
        out["test_b_box0_watershed"] = test_b

    with open(os.path.join(OUT_DIR, "magneticum_comparison.json"), "w") as f:
        json.dump(out, f, indent=2)
    print(f"Saved {os.path.join(OUT_DIR, 'magneticum_comparison.json')}")


if __name__ == "__main__":
    main()
