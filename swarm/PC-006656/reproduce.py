"""
Self-Contained Master Reproduction Script for PC-006656:
Kinetic Stability and Reconnection Onset in Overstretched Thin Current Sheets (OTCS)
in Earth's Magnetotail.

Run command (from inside this directory):
  OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 NUMBA_NUM_THREADS=2 \
    python3 reproduce.py

Produces:
  - results_pc006656.json (all numerical tables & diagnostics)
  - figures/fig1..fig4.png (summary figures; fig5 produced when results_vlasov_closure_test.json exists)
"""
import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["NUMBA_NUM_THREADS"] = "2"

import sys
import json
import math
import time
import numpy as np
from scipy.optimize import brentq, curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from otcs_2d_core import (
    b_weak1_scalar, bz_profile, a_eq_profile,
    flux_tube_volume_and_Cd, solve_2d_variational,
    assemble_2d_matrices, eval_from_matrices, kappa_eff_at_Cd_peak,
    compute_local_aniso_slice, hermite_even_eval
)
from otcs_finite_bz_orbits import measure_chaotic_scattering_fcons, finite_bz_ion_dissipation
from otcs_3d_modes import solve_lhdi_local, solve_bici_local
from otcs_diagnostics import diagnose_2d_otcs_equilibrium, reconstruct_2d_eigenmode
from otcs_magnetotail_test import empirical_magnetotail_profile


def run_benchmark1_zhan2026():
    """
    Benchmark 1: Reproduce Zhan et al. (2026, ApJ 1007:107) Fig. 2e 1D (Bz=0)
    variational energy decomposition and critical anisotropy delta1_crit at
    delta2=0.2, tau=0.1, kx*rho_i=0.1 (kx*L=0.5).
    """
    print("=" * 78)
    print("PART 1: BENCHMARKS 1 (Zhan+2026), 2 (LP82/PCP91), 3 (SS10/MS16)")
    print("=" * 78)
    delta2 = 0.2; tau = 0.1; kx = 0.1; Nz = 8; alpha_z = delta2
    gl_x, gl_w = np.polynomial.legendre.leggauss(32)
    xi = np.linspace(-25.0, 25.0, 120)
    dxi = xi[1] - xi[0]
    w_xi = np.full(len(xi), dxi); w_xi[0] *= 0.5; w_xi[-1] *= 0.5
    wy0 = np.linspace(-4.0, 4.0, 22); wz0 = np.linspace(-4.0, 4.0, 22)
    Psi = np.array([hermite_even_eval(Nz, alpha_z, x) for x in xi]).T
    Tz = np.zeros((Nz, Nz))
    for n in range(Nz):
        m = 2 * n
        Tz[n, n] = alpha_z**2 * (2*m + 1) / 2.0
        if n >= 1:
            Tz[n-1, n] = Tz[n, n-1] = -alpha_z**2 * math.sqrt(m*(m-1)) / 2.0

    # Published reference values extracted directly from Zhan et al. (2026) OSF 10.17605/OSF.IO/R759H
    zhan_pub = {0.0: -0.31161, 0.1: -0.23075, 0.2: -0.09775, 0.3: +0.11137, 0.4: +0.46608}
    rows = []
    print(f"Benchmark 1 (Zhan+2026 1D Bz=0, d2=0.2, tau=0.1, kx*rho_i=0.1):")
    print(f"  {'d1':>4} {'W_tot':>9} {'W_B':>8} {'W_adi':>9} {'W_res_ia':>9} {'W_dJdA':>9} | {'Zhan2026':>9}")
    for d1 in [0.0, 0.1, 0.2, 0.3, 0.4]:
        _, _, _, K_adi, W_res = compute_local_aniso_slice(xi, wy0, wz0, d1, delta2, tau, 1.0, alpha_z, Nz, gl_x, gl_w, Nt=160)
        bx_l = np.array([b_weak1_scalar(x, d1, delta2, tau) for x in xi])
        jy_l = np.gradient(bx_l, xi); djy_l = np.gradient(jy_l, xi)
        mask = np.abs(bx_l) > 5e-3
        dJdA_l = np.interp(xi, xi[mask], -djy_l[mask] / bx_l[mask])
        W_B = Tz + kx**2 * np.eye(Nz)
        W_adi = -(Psi * (w_xi * K_adi)[None, :]) @ Psi.T
        W_dJdA = -(Psi * (w_xi * dJdA_l)[None, :]) @ Psi.T
        W_tot = W_B + W_adi + W_res
        _, vec = np.linalg.eigh(W_tot)
        c = vec[:, 0]
        c_n = c / np.max(np.abs(c @ Psi))
        eB = float(c_n @ (W_B @ c_n))
        eA = float(c_n @ (W_adi @ c_n))
        eR = float(c_n @ (W_res @ c_n))
        eD = float(c_n @ (W_dJdA @ c_n))
        eT = eB + eA + eR
        rows.append({"delta1": d1, "W_tot": eT, "W_B": eB, "W_adi": eA, "W_res_ia": eR, "W_dJdA": eD, "Zhan2026_Wtot": zhan_pub[d1]})
        print(f"  {d1:4.1f} {eT:+9.5f} {eB:8.5f} {eA:+9.5f} {eR:+9.5f} {eD:+9.5f} | {zhan_pub[d1]:+9.5f}")
    # Interpolate delta1_crit
    w_arr = [r["W_tot"] for r in rows]
    d1_crit_ours = 0.2 + (0.0 - w_arr[2]) / (w_arr[3] - w_arr[2]) * 0.1
    d1_crit_zhan = 0.2 + (0.0 - zhan_pub[0.2]) / (zhan_pub[0.3] - zhan_pub[0.2]) * 0.1
    print(f"  Critical 1D anisotropy delta1_crit: ours={d1_crit_ours:.4f} vs Zhan2026={d1_crit_zhan:.4f}")
    return {"table": rows, "delta1_crit_ours": d1_crit_ours, "delta1_crit_zhan": d1_crit_zhan}


def calibrate_finite_bz_orbits(fast_mode=False):
    """
    Part 4: Measure BOTH exact chaotic magnetic-moment/I_z scattering f_cons(kappa_i)
    AND exact finite-Bz ion Landau/Speiser dissipation D_i(gamma, kx, bz), plus
    Pritchett et al. (1991) pure ion-tearing benchmark.
    """
    print("\n" + "=" * 78)
    print("PART 4: EXACT 2D FINITE-Bz LORENTZ-FORCE ION ORBITS (CHAOTIC SCATTERING + D_i)")
    print("=" * 78)
    delta2 = 0.2; tau = 0.1; kx = 0.08
    gamma_arr = np.array([0.002, 0.005, 0.01, 0.02, 0.04, 0.08])
    bz_list = [0.0, 0.04, 0.08, 0.15, 0.28, 0.38] if fast_mode else [0.0, 0.02, 0.04, 0.06, 0.08, 0.11, 0.15, 0.20, 0.28, 0.38]

    # 1. Measure 3D thermal Maxwellian chaotic scattering f_cons(kappa_i) across kappa_i in [0, 0.8]
    scatter_rows = []
    jy0_15 = b_weak1_scalar(1e-3, 0.15, delta2, tau) / 1e-3
    print(f"\n--- Exact Thermal-Maxwellian Chaotic Ion Scattering f_cons(kappa_i) = <exp(-|Delta mu|/mu)> (d1=0.15, d2=0.2) ---")
    print(f"{'bz':>6} {'kappa_i':>8} {'f_cons':>8} {'<|dmu|/mu>':>11} {'f_trap':>8} {'f_mono':>8}")
    np_s, nph_s, nv_s = (8, 8, 5) if fast_mode else (12, 12, 7)
    for bz in bz_list:
        kap = bz / math.sqrt(jy0_15)
        fc, dmu, ftr = measure_chaotic_scattering_fcons(0.15, delta2, tau, bz, n_pitch=np_s, n_phase=nph_s, n_speed=nv_s, dt=0.045)
        fc_m1, _, _ = measure_chaotic_scattering_fcons(0.15, delta2, tau, bz, n_pitch=np_s, n_phase=nph_s, n_speed=1, dt=0.045)
        scatter_rows.append({"bz": bz, "kappa_i": float(kap), "f_cons": fc, "mean_dmu": dmu, "frac_trapped": ftr, "f_cons_monoenergetic": fc_m1})
        print(f"{bz:6.3f} {kap:8.4f} {fc:8.4f} {dmu:11.4f} {ftr:8.4f} {fc_m1:8.4f}")

    # Resolution check on thermal chaotic scattering at bz = 0.15 (kappa_i ~ 0.30)
    fc_c, _, _ = measure_chaotic_scattering_fcons(0.15, delta2, tau, 0.15, n_pitch=8, n_phase=8, n_speed=5, dt=0.06)
    fc_m, _, _ = measure_chaotic_scattering_fcons(0.15, delta2, tau, 0.15, n_pitch=12, n_phase=12, n_speed=7, dt=0.045)
    fc_f = fc_m if fast_mode else measure_chaotic_scattering_fcons(0.15, delta2, tau, 0.15, n_pitch=16, n_phase=16, n_speed=11, dt=0.03)[0]
    print(f"Scattering resolution check (bz=0.15): f_cons coarse={fc_c:.4f}, med={fc_m:.4f}, fine={fc_f:.4f}")

    # Note physical Buchner-Zelenyi (1989) behavior:
    # For kappa_i << 1: quasi-adiabatic I_z conserved (f_cons near 1 at small kappa_i,
    # dips to minimum ~0.3-0.5 in the chaotic resonance window kappa_i ~ 0.3-0.8, and rises
    # back toward 1 for magnetized guiding-center ions at kappa_i >> 1!).
    # Fit smooth empirical chaotic-scattering preservation curve on kappa_i in [0, 0.8]:
    k_sc = np.array([r["kappa_i"] for r in scatter_rows])
    f_sc = np.array([r["f_cons"] for r in scatter_rows])

    # 2. Measure finite-Bz ion Landau/Speiser dissipation D_i(gamma, kx, bz)
    D_rows = []
    bz_D = [0.0, 0.03, 0.06, 0.10, 0.16, 0.25]
    print(f"\n--- Exact Finite-Bz Ion Landau/Speiser Dissipation D_i(gamma, bz) (d1=0.15, d2=0.2, kx=0.08) ---")
    print(f"{'bz':>6} {'kappa_i':>8} {'D(0.005)':>10} {'D(0.010)':>10} {'D(0.020)':>10} {'D(0.040)':>10} {'D(0.080)':>10}")
    for bz in bz_D:
        kap = bz / math.sqrt(jy0_15)
        D_v = finite_bz_ion_dissipation(0.15, delta2, tau, bz, kx, gamma_arr,
                                        n_z=25, n_vx=9, n_vy=11, n_vz=9, T_max=65.0, dt=0.12)
        D_rows.append({"bz": bz, "kappa_i": float(kap), "D_gamma": {f"{g:.3f}": float(dv) for g, dv in zip(gamma_arr, D_v)}})
        print(f"{bz:6.3f} {kap:8.4f} {D_v[1]:10.5f} {D_v[2]:10.5f} {D_v[3]:10.5f} {D_v[4]:10.5f} {D_v[5]:10.5f}")

    # Resolution check on D_i at bz = 0.06
    Dc = finite_bz_ion_dissipation(0.15, delta2, tau, 0.06, kx, np.array([0.01, 0.04]), n_z=19, n_vx=7, n_vy=9, n_vz=7, T_max=55.0, dt=0.15)
    Dm = finite_bz_ion_dissipation(0.15, delta2, tau, 0.06, kx, np.array([0.01, 0.04]), n_z=25, n_vx=9, n_vy=11, n_vz=9, T_max=65.0, dt=0.12)
    Df = finite_bz_ion_dissipation(0.15, delta2, tau, 0.06, kx, np.array([0.01, 0.04]), n_z=33, n_vx=11, n_vy=13, n_vz=11, T_max=85.0, dt=0.09)
    print(f"D_i resolution check (bz=0.06): D(0.01) coarse={Dc[0]:.5f}, med={Dm[0]:.5f}, fine={Df[0]:.5f}")

    # Fit D_i(gamma, kappa_i)
    g_pts, k_pts, d_pts = [], [], []
    for r in D_rows:
        for gs, dv in r["D_gamma"].items():
            g_pts.append(float(gs)); k_pts.append(r["kappa_i"]); d_pts.append(dv)
    g_pts = np.array(g_pts); k_pts = np.array(k_pts); d_pts = np.array(d_pts)
    def D_model(X, a0, gsat, kD, qD):
        g, k = X
        return a0 * (g / (1.0 + g / gsat)) / (1.0 + (k / kD) ** qD)
    pD, _ = curve_fit(D_model, (g_pts, k_pts), d_pts, p0=[6.0, 0.06, 0.30, 2.0], bounds=([0.1, 0.005, 0.05, 0.5], [100.0, 1.0, 2.0, 6.0]))
    rmse_D = float(np.sqrt(np.mean((D_model((g_pts, k_pts), *pD) - d_pts) ** 2)))
    D_fit = {"a0_ref": float(pD[0]), "gsat_ref": float(pD[1]), "kD": float(pD[2]), "qD": float(pD[3]),
             "kx_ref": kx, "Leff_ref": float(1.0 / jy0_15), "rmse": rmse_D}
    print(f"Fitted D_i(gamma, kappa_i): a0={pD[0]:.3f}, gsat={pD[1]:.4f}, kD={pD[2]:.3f}, qD={pD[3]:.2f} (RMSE={rmse_D:.5f})")

    # Pritchett et al. (1991) pure ion-tearing benchmark (rho_i/L=1, kx*L=0.5, bz=0)
    g_p = np.array([0.05, 0.10, 0.125, 0.15, 0.18, 0.22])
    D_p = finite_bz_ion_dissipation(0.0, 1.0, 0.1, 0.0, 0.5, g_p, n_z=25, n_vx=9, n_vy=11, n_vz=9, T_max=30.0, dt=0.05)
    z_g = np.linspace(-10.0, 10.0, 400)
    a1 = 1.0 / np.cosh(0.7 * z_g)
    da1 = np.gradient(a1, z_g)
    W_free_p = float(np.trapezoid(da1**2 + 0.5**2 * a1**2 - 2.0 / np.cosh(z_g)**2 * a1**2, z_g) / np.trapezoid(a1**2, z_g))
    g_root_p = float(np.interp(-W_free_p, D_p, g_p))
    print(f"Pritchett+1991 pure ion-tearing benchmark (rho_i/L=1, kx*L=0.5): gamma/Omega_i0 = {g_root_p:.4f}")

    return {
        "chaotic_scattering": scatter_rows,
        "scatter_resolution_check": {"coarse": fc_c, "medium": fc_m, "fine": fc_f},
        "dissipation_rows": D_rows,
        "D_resolution_check": {"coarse": float(Dc[0]), "medium": float(Dm[0]), "fine": float(Df[0])},
        "D_fit": D_fit,
        "pritchett1991_benchmark": {"delta2": 1.0, "kxL": 0.5, "W_free": W_free_p, "gamma_ion_tearing": g_root_p},
        "k_sc": k_sc.tolist(), "f_sc": f_sc.tolist(),
    }


def invert_gamma_kin(neg_lam, kx_eff, L_eff_rho, kappa_i, tau, D_fit):
    if neg_lam <= 0.0:
        return 0.0
    scale_a0 = (1.1 / (1.0 + tau)) * (D_fit["kx_ref"] / max(kx_eff, 1e-4)) * math.sqrt(D_fit["Leff_ref"] / max(L_eff_rho, 0.3))
    a0 = D_fit["a0_ref"] * scale_a0
    gsat = D_fit["gsat_ref"] * (kx_eff / D_fit["kx_ref"])
    bz_fac = 1.0 / (1.0 + (kappa_i / D_fit["kD"]) ** D_fit["qD"])
    def eq(g):
        return a0 * bz_fac * (g / (1.0 + g / gsat)) + (g * g) / (1.0 + tau) - neg_lam
    try:
        return float(brentq(eq, 0.0, 2.0, xtol=1e-7))
    except Exception:
        return float(math.sqrt(max(0.0, neg_lam * (1.0 + tau))))


def main():
    fast_mode = ("--fast" in sys.argv)
    t_start = time.time()
    out = {"mode": "fast" if fast_mode else "full"}

    # PART 1: Benchmarks 1, 2, 3
    out["benchmark1_zhan2026"] = run_benchmark1_zhan2026()

    delta2 = 0.2; tau = 0.1; L0 = 1.0 / delta2
    gl_x, gl_w = np.polynomial.legendre.leggauss(48)

    z_test = np.linspace(2.0 * L0, 50.0 * L0, 25)
    _, _, _, Cd0, _, _, _ = flux_tube_volume_and_Cd(z_test, 0.0, delta2, tau, 0.03, 0.0, 30.0*L0, 5.0*L0, gl_x, gl_w)
    lp_thresh = {}
    for bz0 in [0.03, 0.05, 0.08]:
        L_crit = float(brentq(lambda Lr: solve_2d_variational(delta1=0.0, delta2=delta2, tau=tau, bz0=bz0, alpha_h=0.0,
                                                              L_zeta=Lr*L0, zeta_h=0.5*Lr*L0, ell_h=5.0*L0, Nx=14, Nz=10)["lam_min"],
                              10.0, 50.0, xtol=1e-2))
        kxL = math.pi / L_crit
        lp_thresh[f"bz0_{bz0:.2f}"] = {"L_crit_over_L0": L_crit, "kxL_crit": kxL, "kxL_over_bz0": kxL / bz0, "pi_bz0": math.pi * bz0}
        print(f"Benchmark 2 (LP82/PCP91) bz0={bz0:.2f}: L_crit/L0={L_crit:.2f}, kxL_crit={kxL:.4f} (kxL/bz0={kxL/bz0:.2f} vs pi=3.14)")
    out["benchmark2_lembege_pellat"] = {"Cd_uniform_min": float(Cd0.min()), "Cd_uniform_max": float(Cd0.max()), "thresholds": lp_thresh}

    z_h = np.linspace(5.0 * L0, 55.0 * L0, 101)
    Vh, LHh, _, Cdh, _, bzh, _ = flux_tube_volume_and_Cd(z_h, 0.0, delta2, tau, 0.03, 3.0, 30.0*L0, 5.0*L0, gl_x, gl_w)
    Qh = np.gradient(Vh, z_h) / (delta2 * bzh * Vh)
    ipk = int(np.argmax(Cdh))
    out["benchmark3_sitnov_schindler"] = {
        "eps1": 0.03, "eps2": 0.2, "alpha": 3.0,
        "Cd_peak": float(Cdh[ipk]), "Cd_sq_over_gamma": float(Cdh[ipk]**2 / (5.0/3.0)),
        "peak_offset_L0": float((z_h[ipk] - 30.0*L0) / L0),
        "Q_at_peak": float(Qh[ipk]), "two_over_gammaQ": float(2.0 / ((5.0/3.0)*Qh[ipk])),
    }
    print(f"Benchmark 3 (SS10/MS16): Cd_peak={Cdh[ipk]:.4f}, Cd^2/(5/3)={Cdh[ipk]**2/(5/3):.3f}, 2/(5/3*Q)={2/((5/3)*Qh[ipk]):.3f} at dx/L0={(z_h[ipk]-30*L0)/L0:.2f}")

    # PART 2: 4-Level Basis & Quadrature Convergence Audit (+ 1 level beyond relied-upon)
    print("\n" + "=" * 78)
    print("PART 2: 4-LEVEL 2D CONVERGENCE AUDIT & BOUNDARY-CONDITION SENSITIVITY")
    print("=" * 78)
    # Flagship thinned OTCS with Bz-hump: d1=0.10, d2=0.30, tau=0.10, bz0=0.05, alpha=3.0, ell_h=4*L0c, L_zeta=24*L0c
    # Demonstrates convergence on BOTH Model I (strict I_z, stable > 0) and Model II (chaotic f_cons=0.60, unstable < 0)!
    d2_c = 0.30; L0_c = 1.0 / d2_c
    levels = [
        ("L1_coarse",     10,  6,  64, 32,  96,  7, 14,  90),
        ("L2_medium",     14, 10,  96, 48, 120, 11, 16, 110),
        ("L3_production", 18, 12, 128, 64, 144, 15, 18, 140),
        ("L4_beyond",     24, 16, 160, 80, 180, 19, 20, 170),
    ]
    if fast_mode:
        levels = levels[:3]
    conv_rows = []
    print(f"{'Level':>14} {'(Nx,Nz)':>9} {'Na,Nq':>8} {'lam_M1':>11} {'lam_M2':>11} {'lam_MHD':>11} {'E_B':>9} {'E_adi':>10} {'E_res':>9} {'E_comp':>9} {'time':>6}")
    for name, Nx, Nz, Na, Nq, Nxi, Nzeq, nv, ntorb in levels:
        t1 = time.time()
        mats = assemble_2d_matrices(delta1=0.10, delta2=d2_c, tau=0.1, bz0=0.05, alpha_h=3.0,
                                    L_zeta=24.0*L0_c, zeta_h=13.0*L0_c, ell_h=4.0*L0_c,
                                    Nx=Nx, Nz=Nz, n_fl_a=Na, n_fl_q=Nq, n_xi_z=Nxi, n_zeta_eq=Nzeq,
                                    n_v=nv, Nt_orb=ntorb)
        r1 = eval_from_matrices(mats, f_cons=1.0)
        r2 = eval_from_matrices(mats, f_cons=0.60)
        rm = eval_from_matrices(mats, f_cons=0.60, gamma_eff_override=5.0/3.0)
        dt_l = time.time() - t1
        conv_rows.append({
            "level": name, "Nx": Nx, "Nz": Nz, "Na": Na, "Nq": Nq, "Nxi": Nxi, "Nzeq": Nzeq, "nv": nv,
            "lam_M1": r1["lam_min"], "lam_M2": r2["lam_min"], "lam_MHD": rm["lam_min"],
            "E_B": r2["E_B"], "E_adi": r2["E_adi"], "E_res_ia": r2["E_res_ia"], "E_comp": r2["E_comp"],
            "E_B_M1": r1["E_B"], "E_res_M1": r1["E_res_ia"], "E_comp_M1": r1["E_comp"],
            "Cd_max": r1["Cd_max"], "Cd_eff_max": r1["Cd_eff_max"], "elapsed_s": dt_l
        })
        print(f"{name:>14} ({Nx:2d},{Nz:2d})   {Na:3d},{Nq:2d}  {r1['lam_min']:+11.6f} {r2['lam_min']:+11.6f} {rm['lam_min']:+11.6f} {r2['E_B']:9.5f} {r2['E_adi']:+10.5f} {r2['E_res_ia']:9.5f} {r2['E_comp']:9.5f} {dt_l:5.1f}s")
    out["convergence_4level"] = conv_rows

    mats_neu = assemble_2d_matrices(delta1=0.10, delta2=d2_c, tau=0.1, bz0=0.05, alpha_h=3.0,
                                    L_zeta=24.0*L0_c, zeta_h=13.0*L0_c, ell_h=4.0*L0_c,
                                    Nx=18, Nz=12, n_fl_a=128, n_fl_q=64, n_xi_z=144, n_zeta_eq=15,
                                    bc_earth="neumann", n_v=18, Nt_orb=140)
    rn1 = eval_from_matrices(mats_neu, f_cons=1.0)
    rn2 = eval_from_matrices(mats_neu, f_cons=0.60)
    out["bc_sensitivity"] = {
        "dirichlet_lam_M1": conv_rows[2]["lam_M1"], "neumann_lam_M1": rn1["lam_min"],
        "dirichlet_lam_M2": conv_rows[2]["lam_M2"], "neumann_lam_M2": rn2["lam_min"],
    }
    print(f"BC sensitivity (L3): Dirichlet M1={conv_rows[2]['lam_M1']:+.6f} / M2={conv_rows[2]['lam_M2']:+.6f} vs Open-Earthward Neumann M1={rn1['lam_min']:+.6f} / M2={rn2['lam_min']:+.6f}")

    # PART 3: Overstretching & Off-Diagonal Speiser Stress
    print("\n" + "=" * 78)
    print("PART 3: 2D OTCS OVERSTRETCHING & OFF-DIAGONAL SPEISER STRESS")
    print("=" * 78)
    eq_summary = []
    print(f"{'d1':>5} {'L_TCS/r(0)':>11} {'L_TCS/r(30L)':>13} {'L_H/r(30L)':>11} {'f_xz(0)':>8} {'f_xz(30L)':>10} {'Cd_max':>7} {'Cd_eff':>8}")
    for d1 in [0.0, 0.05, 0.10, 0.15, 0.20, 0.30]:
        eq = diagnose_2d_otcs_equilibrium(d1, delta2=0.2, tau=0.1, bz0=0.03, alpha_h=3.0,
                                          L_zeta=60.0*L0, zeta_h=30.0*L0, ell_h=5.0*L0, n_zeta=61)
        row = {
            "delta1": d1,
            "L_TCS_over_rho_0": float(eq["L_TCS_over_rho_loc"][0]),
            "L_TCS_over_rho_mid": float(eq["L_TCS_over_rho_loc"][30]),
            "L_TCS_over_rho_end": float(eq["L_TCS_over_rho_loc"][60]),
            "L_H_over_rho_mid": float(eq["L_H"][30] / eq["rho_i_loc"][30]),
            "L_H_over_L_eff_mid": float(eq["L_H_over_L_eff"][30]),
            "f_xz_0": float(eq["f_xz"][0]),
            "f_xz_mid": float(eq["f_xz"][30]),
            "f_xz_end": float(eq["f_xz"][60]),
            "Cd_max": float(np.max(eq["Cd"])),
            "Cd_eff_max": float(np.max(eq["Cd_eff"])),
        }
        eq_summary.append(row)
        print(f"{d1:5.2f} {row['L_TCS_over_rho_0']:11.3f} {row['L_TCS_over_rho_mid']:13.3f} {row['L_H_over_rho_mid']:11.3f} {row['f_xz_0']:8.3f} {row['f_xz_mid']:10.3f} {row['Cd_max']:7.3f} {row['Cd_eff_max']:8.3f}")
    out["part3_overstretching"] = eq_summary

    # PART 4: Exact Finite-Bz Lorentz Orbits
    calib = calibrate_finite_bz_orbits(fast_mode=fast_mode)
    out["part4_finite_bz_orbits"] = calib
    k_sc = np.array(calib["k_sc"]); f_sc = np.array(calib["f_sc"])
    D_fit = calib["D_fit"]
    f_cons_fn = lambda kap: float(np.interp(kap, k_sc, f_sc))

    # PART 5: 2D Parametric Stability Phase Diagrams (Model I: f_cons=1 vs Model II: chaotic f_cons(kap))
    print("\n" + "=" * 78)
    print("PART 5: 2D PARAMETRIC STABILITY PHASE DIAGRAMS (MODEL I vs MODEL II)")
    print("=" * 78)
    L_box_A = 24.0 * L0; zh_A = 13.0 * L0; ell_A = 3.5 * L0; bz0_A = 0.05
    d1_scan = [0.0, 0.10, 0.20] if fast_mode else [0.0, 0.05, 0.10, 0.15, 0.20, 0.30]
    ah_scan = [0.0, 1.5, 3.0] if fast_mode else [0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0]
    scanA = []
    print(f"\nScan A (bz0={bz0_A}, L_box=24*L0, ell_h=3.5*L0, d2=0.2, tau=0.1, Nx=14, Nz=10):")
    print(f"{'d1':>5} {'alpha':>5} {'kap':>6} {'f_cons':>7} {'lam_M1':>10} {'gam_M1':>9} {'lam_M2':>10} {'gam_M2':>9} {'lam_MHD':>10} {'dx_df':>6} {'dx_xl':>6}")
    for d1 in d1_scan:
        for ah in ah_scan:
            mats = assemble_2d_matrices(delta1=d1, delta2=delta2, tau=tau, bz0=bz0_A, alpha_h=ah,
                                        L_zeta=L_box_A, zeta_h=zh_A, ell_h=ell_A, Nx=14, Nz=10,
                                        n_fl_a=96, n_fl_q=48, n_xi_z=96, n_zeta_eq=7, n_v=14, Nt_orb=100)
            kap_eff, Leff_h_loc, _ = kappa_eff_at_Cd_peak(mats)
            fc = f_cons_fn(kap_eff)
            r1 = eval_from_matrices(mats, f_cons=1.0)
            r2 = eval_from_matrices(mats, f_cons=fc)
            rm = eval_from_matrices(mats, f_cons=fc, gamma_eff_override=5.0/3.0)
            eig1 = reconstruct_2d_eigenmode(r1, 14, 10)
            eig2 = reconstruct_2d_eigenmode(r2, 14, 10)
            g1 = invert_gamma_kin(-r1["lam_min"], eig1["kx_eff"], Leff_h_loc, kap_eff, tau, D_fit)
            g2 = invert_gamma_kin(-r2["lam_min"], eig2["kx_eff"], Leff_h_loc, kap_eff, tau, D_fit)
            row = {
                "delta1": d1, "alpha": ah, "kappa_eff": float(kap_eff), "f_cons": fc,
                "Cd_max": r1["Cd_max"], "Cd_eff_max": r1["Cd_eff_max"],
                "lam_M1": r1["lam_min"], "gamma_M1": g1,
                "lam_M2": r2["lam_min"], "gamma_M2": g2,
                "lam_MHD_M2": rm["lam_min"],
                "kx_eff_M2": eig2["kx_eff"],
                "zeta_peak_minus_zh_L0": (eig2["zeta_peak"] - zh_A) / L0,
                "zeta_df_minus_zh_L0": (eig2["zeta_df"] - zh_A) / L0,
                "zeta_xline_minus_zh_L0": (eig2["zeta_xline"] - zh_A) / L0,
            }
            scanA.append(row)
            if ah in (0.0, 1.0, 2.0, 3.0):
                print(f"{d1:5.2f} {ah:5.1f} {kap_eff:6.3f} {fc:7.3f} {r1['lam_min']:+10.5f} {g1:9.5f} {r2['lam_min']:+10.5f} {g2:9.5f} {rm['lam_min']:+10.5f} {row['zeta_df_minus_zh_L0']:+6.2f} {row['zeta_xline_minus_zh_L0']:+6.2f}")
    out["part5_scanA_aniso_vs_alpha"] = scanA

    # Scan B: Sheet thickness / embedding delta2 = rho_i / L_H
    print("\nScan B: Sheet thickness delta2 (d1=0.10, bz0=0.05, alpha=2.5, ell_h=4*L0, L_box=24*L0):")
    scanB = []
    for d2 in ([0.10, 0.20, 0.40] if fast_mode else [0.10, 0.15, 0.20, 0.30, 0.40]):
        L0b = 1.0 / d2
        mats_b = assemble_2d_matrices(delta1=0.10, delta2=d2, tau=tau, bz0=0.05, alpha_h=2.5,
                                      L_zeta=24.0*L0b, zeta_h=13.0*L0b, ell_h=4.0*L0b, Nx=14, Nz=10,
                                      n_fl_a=96, n_fl_q=48, n_xi_z=96, n_zeta_eq=7, n_v=14, Nt_orb=100)
        kap_eff, Leff_h_loc, _ = kappa_eff_at_Cd_peak(mats_b)
        fc = f_cons_fn(kap_eff)
        r1 = eval_from_matrices(mats_b, f_cons=1.0)
        r2 = eval_from_matrices(mats_b, f_cons=fc)
        eig2 = reconstruct_2d_eigenmode(r2, 14, 10)
        g1 = invert_gamma_kin(-r1["lam_min"], eig2["kx_eff"], Leff_h_loc, kap_eff, tau, D_fit)
        g2 = invert_gamma_kin(-r2["lam_min"], eig2["kx_eff"], Leff_h_loc, kap_eff, tau, D_fit)
        scanB.append({"delta2": d2, "L_H_over_rho": 1.0/d2, "L_eff_over_rho_hump": float(Leff_h_loc),
                      "kappa_eff": float(kap_eff), "f_cons": fc,
                      "lam_M1": r1["lam_min"], "gamma_M1": g1, "lam_M2": r2["lam_min"], "gamma_M2": g2})
        print(f"  delta2={d2:.2f} (L_H={1/d2:4.1f}, L_eff={Leff_h_loc:4.2f}): kap={kap_eff:.3f}, fc={fc:.3f}, M1={r1['lam_min']:+.5f} (g={g1:.5f}), M2={r2['lam_min']:+.5f} (g={g2:.5f})")
    out["part5_scanB_thickness"] = scanB

    # Scan C: Bz profile (bz0 and hump width ell_h/L0)
    print("\nScan C: Bz profile (bz0 & ell_h/L0) at d1=0.10, d2=0.2, alpha=2.5:")
    scanC_bz0 = []
    for bz0 in ([0.02, 0.05, 0.12] if fast_mode else [0.02, 0.03, 0.05, 0.08, 0.12]):
        mats_c = assemble_2d_matrices(delta1=0.10, delta2=delta2, tau=tau, bz0=bz0, alpha_h=2.5,
                                      L_zeta=24.0*L0, zeta_h=13.0*L0, ell_h=4.0*L0, Nx=14, Nz=10,
                                      n_fl_a=96, n_fl_q=48, n_xi_z=96, n_zeta_eq=7, n_v=14, Nt_orb=100)
        kap_eff, Leff_h_loc, _ = kappa_eff_at_Cd_peak(mats_c)
        fc = f_cons_fn(kap_eff)
        r1 = eval_from_matrices(mats_c, f_cons=1.0)
        r2 = eval_from_matrices(mats_c, f_cons=fc)
        eig2 = reconstruct_2d_eigenmode(r2, 14, 10)
        g2 = invert_gamma_kin(-r2["lam_min"], eig2["kx_eff"], Leff_h_loc, kap_eff, tau, D_fit)
        scanC_bz0.append({"bz0": bz0, "kappa_eff": float(kap_eff), "f_cons": fc, "Cd_max": r2["Cd_max"],
                          "lam_M1": r1["lam_min"], "lam_M2": r2["lam_min"], "gamma_M2": g2})
        print(f"  bz0={bz0:.2f}: Cd={r2['Cd_max']:.3f}, kap={kap_eff:.3f}, fc={fc:.3f}, M1={r1['lam_min']:+.5f}, M2={r2['lam_min']:+.5f}, g2={g2:.5f}")

    scanC_ell = []
    for ell_r in ([2.0, 5.0, 12.0] if fast_mode else [2.0, 3.5, 5.0, 8.0, 12.0]):
        mats_e = assemble_2d_matrices(delta1=0.10, delta2=delta2, tau=tau, bz0=0.05, alpha_h=2.5,
                                      L_zeta=30.0*L0, zeta_h=15.0*L0, ell_h=ell_r*L0, Nx=14, Nz=10,
                                      n_fl_a=96, n_fl_q=48, n_xi_z=96, n_zeta_eq=7, n_v=14, Nt_orb=100)
        kap_eff, Leff_h_loc, _ = kappa_eff_at_Cd_peak(mats_e)
        fc = f_cons_fn(kap_eff)
        r1 = eval_from_matrices(mats_e, f_cons=1.0)
        r2 = eval_from_matrices(mats_e, f_cons=fc)
        eig2 = reconstruct_2d_eigenmode(r2, 14, 10)
        g2 = invert_gamma_kin(-r2["lam_min"], eig2["kx_eff"], Leff_h_loc, kap_eff, tau, D_fit)
        scanC_ell.append({"ell_h_over_L0": ell_r, "Cd_max": r2["Cd_max"], "lam_M1": r1["lam_min"], "lam_M2": r2["lam_min"], "gamma_M2": g2})
        print(f"  ell_h/L0={ell_r:4.1f}: Cd={r2['Cd_max']:.3f}, M1={r1['lam_min']:+.5f}, M2={r2['lam_min']:+.5f}, g2={g2:.5f}")
    out["part5_scanC_bz0"] = scanC_bz0
    out["part5_scanC_ell"] = scanC_ell

    # PART 6: Competing 3D Modes (Oblique Tearing, BICI, Flapping, Edge EM-LHDI)
    print("\n" + "=" * 78)
    print("PART 6: COMPETING 3D MODES (OBLIQUE TEARING, BICI, FLAPPING, EDGE EM-LHDI)")
    print("=" * 78)
    mats_flag = assemble_2d_matrices(delta1=0.10, delta2=delta2, tau=tau, bz0=0.05, alpha_h=3.0,
                                     L_zeta=24.0*L0, zeta_h=13.0*L0, ell_h=3.5*L0, Nx=14, Nz=10,
                                     n_fl_a=96, n_fl_q=48, n_xi_z=96, n_zeta_eq=7, n_v=14, Nt_orb=100)
    kap_flag, _, _ = kappa_eff_at_Cd_peak(mats_flag)
    fc_flag = f_cons_fn(kap_flag)
    r_f2 = eval_from_matrices(mats_flag, f_cons=fc_flag)
    ky_max = math.sqrt(max(0.0, -r_f2["lam_min"]))
    Ly_min_rho = math.pi / ky_max if ky_max > 1e-6 else float("inf")
    print(f"6A. Oblique tearing cutoff (d1=0.10, alpha=3.0, M2, kap={kap_flag:.3f}, fc={fc_flag:.3f}): lam(0)={r_f2['lam_min']:+.5f} => ky_max*rho_i={ky_max:.4f}, L_y_min={Ly_min_rho:.1f} rho_i (~{Ly_min_rho*0.047:.2f} R_E)")

    z_g = np.linspace(2.0 * L0, 22.0 * L0, 91)
    comp_3d = []
    print("\n6B. 2D Tearing/IDMR vs 3D BICI & Flapping (bz0=0.05, alpha=3.0, ell_h=3.5*L0, L_box=24*L0):")
    print(f"{'d1':>5} {'p_bg':>5} {'lam_M1':>9} {'lam_M2':>9} {'gam_M2':>9} {'I_int':>7} {'g_flute':>9} {'g_BICI':>9} {'g_flap':>9}")
    for d1 in ([0.0, 0.10] if fast_mode else [0.0, 0.10, 0.20]):
        V_a, LH_a, Leff_a, Cd_a, _, bz_a, th_a = flux_tube_volume_and_Cd(z_g, d1, delta2, tau, 0.05, 3.0, 13.0*L0, 3.5*L0, gl_x, gl_w)
        P_a = th_a ** (-2.0) * ((1.0 / (1.0 - d1) + tau) / (1.0 + tau))
        dV = np.gradient(V_a, z_g); dP = np.gradient(P_a, z_g); dbz = np.gradient(bz_a, z_g)
        ipk = int(np.argmax(Cd_a))
        jy0_pk = (1.0 / th_a[ipk]) / Leff_a[ipk]
        for p_bg in ([0.0, 0.5, 1.0] if fast_mode else [0.0, 0.2, 0.5, 1.0]):
            # Consistent background halo pressure matching n_a = exp(-2*delta2*a) + p_bg (gamma_eff carries (1-d1)^-1)
            mt = assemble_2d_matrices(delta1=d1, delta2=delta2, tau=tau, bz0=0.05, alpha_h=3.0,
                                      L_zeta=24.0*L0, zeta_h=13.0*L0, ell_h=3.5*L0, Nx=14, Nz=10,
                                      n_fl_a=96, n_fl_q=48, n_xi_z=96, n_zeta_eq=7, n_v=14, Nt_orb=100,
                                      p_bg=p_bg * float(th_a[ipk] ** (-2.0)))
            kap_pk, Leff_loc_pk, _ = kappa_eff_at_Cd_peak(mt)
            fc_pk = f_cons_fn(kap_pk)
            rt1 = eval_from_matrices(mt, f_cons=1.0)
            rt2 = eval_from_matrices(mt, f_cons=fc_pk)
            eig2 = reconstruct_2d_eigenmode(rt2, 14, 10)
            gt2 = invert_gamma_kin(-rt2["lam_min"], eig2["kx_eff"], Leff_loc_pk, kap_pk, tau, D_fit)
            bici = solve_bici_local(float(bz_a[ipk]), float(dbz[ipk]), float(jy0_pk), float(th_a[ipk]**-2),
                                    float(V_a[ipk]), float(dV[ipk]), float(dP[ipk]), float(P_a[ipk]),
                                    delta1=d1, tau=tau, p_bg=p_bg * float(P_a[ipk]))
            comp_3d.append({
                "delta1": d1, "p_bg_ratio": p_bg, "lam_M1": rt1["lam_min"], "lam_M2": rt2["lam_min"],
                "gamma_tear_M2": gt2, "I_int": bici["I_int"], "gamma_mhd_flute": bici["gamma_mhd_flute"],
                "gamma_bici_kin": bici["gamma_bici_kin"], "gamma_flap": bici["gamma_flap"],
            })
            print(f"{d1:5.2f} {p_bg:5.1f} {rt1['lam_min']:+9.5f} {rt2['lam_min']:+9.5f} {gt2:9.5f} {bici['I_int']:7.2f} {bici['gamma_mhd_flute']:9.5f} {bici['gamma_bici_kin']:9.5f} {bici['gamma_flap']:9.5f}")
    out["part6_3d_competition"] = {"oblique_ky_max": ky_max, "Ly_min_rho": Ly_min_rho, "table": comp_3d}

    # 6C. EM LHDI profiles across sheet (mi/me=1836)
    xi_lh = np.array([0.5, 1.5, 2.5, 4.0, 6.0, 8.5, 11.0, 14.0, 17.0])
    lhdi_out = {}
    for d1 in [0.0, 0.15, 0.25, 0.35]:
        prof_rows = []
        for x in xi_lh:
            bx = b_weak1_scalar(x, d1, delta2, tau)
            n = max(1.0 - bx*bx, 1e-5)
            bp = b_weak1_scalar(x + 0.05, d1, delta2, tau); bm = b_weak1_scalar(x - 0.05, d1, delta2, tau)
            iLn = abs((max(1.0 - bp*bp, 1e-6) - max(1.0 - bm*bm, 1e-6)) / 0.10) / n
            g_lh, kyre = solve_lhdi_local(iLn, bx, n, tau=tau, mi_me=1836.0)
            prof_rows.append({"xi": float(x), "beta_i": float(n/((1+tau)*bx*bx)), "gamma_LHDI": g_lh, "ky_rho_e": kyre})
        lhdi_out[f"d1_{d1:.2f}"] = prof_rows
    out["part6_lhdi_profiles"] = lhdi_out
    print("\n6C. EM-LHDI (mi/me=1836): " +
          ", ".join([f"d1={k[3:]}: core(<=1.5)={max(r['gamma_LHDI'] for r in v if r['xi']<=1.5):.4f}, edge_max={max(r['gamma_LHDI'] for r in v):.4f}" for k, v in lhdi_out.items()]))

    # PART 7: Quantitative Test at Observed Earth Magnetotail Distances (-12 to -35 R_E)
    print("\n" + "=" * 78)
    print("PART 7: OBSERVED EARTH MAGNETOTAIL DOWNTAIL ONSET TEST (-12 to -35 R_E)")
    print("=" * 78)
    X_list = [-12.0, -15.0, -18.0, -20.0, -25.0, -30.0, -35.0]
    X_fine = np.linspace(-10.0, -36.0, 261)
    p0_A = empirical_magnetotail_profile(-10.0, model="A", growth_phase=True)
    L0_anc = 0.20
    psi_A = np.zeros_like(X_fine)
    for i in range(1, len(X_fine)):
        pm = empirical_magnetotail_profile(0.5 * (X_fine[i-1] + X_fine[i]), model="A", growth_phase=True)
        psi_A[i] = psi_A[i-1] + (pm["Bz_nT"] / p0_A["B0_nT"]) * (abs(X_fine[i] - X_fine[i-1]) / L0_anc)

    tail_results = {"model_A_growth": [], "model_B_growth": [], "model_A_thin_onset": [], "dipolar_ablation": []}
    ah_grid = np.array([0.0, 1.0, 2.5, 5.0])
    X_run = [-12.0, -18.0, -25.0, -35.0] if fast_mode else X_list
    for model_key, model_id in [("model_A_growth", "A"), ("model_B_growth", "B")]:
        print(f"\n--- Empirical Magnetotail Model {model_id} (Early/Mid Growth Phase L_H=0.50 R_E*(|X|/20)^0.5 + Dipolar Slope) ---")
        print(f"{'X_RE':>6} {'B0':>5} {'Bz':>5} {'bz0':>6} {'Ldip':>5} {'L_Sch':>6} | {'d1':>4} {'Leff/r':>6} {'kap':>5} {'Cd_0':>5} {'Cd_25':>5} {'acM1':>6} {'acM2':>6} {'g_M2':>7} {'t_gr(s)':>8}")
        for X_RE in X_run:
            pr = empirical_magnetotail_profile(X_RE, model=model_id, growth_phase=True)
            # Exact local empirical dipolar scale length L_dip = -(d ln Bz / d|X|)^{-1} in R_E
            pr_m = empirical_magnetotail_profile(X_RE + 0.5, model=model_id, growth_phase=True)
            pr_p = empirical_magnetotail_profile(X_RE - 0.5, model=model_id, growth_phase=True)
            dlnBz_dR = math.log(pr_m["Bz_nT"] / pr_p["Bz_nT"]) / 1.0
            L_dip_RE = 1.0 / max(dlnBz_dR, 1e-4)
            beta_dip = dlnBz_dR * pr["rho_i0_RE"]

            idx_f = int(np.argmin(np.abs(X_fine - X_RE)))
            L_iso_Sch_rho = (L0_anc * math.exp(min(psi_A[idx_f], 20.0))) / pr["rho_i0_RE"]
            L_H_RE = 0.50 * (abs(X_RE) / 20.0) ** 0.5
            d2_loc = min(0.35, pr["rho_i0_RE"] / L_H_RE)
            L0_loc = 1.0 / d2_loc
            bz0 = pr["bz_ratio"]; tau_x = pr["tau"]
            L_box_RE = min(10.0, max(5.0, abs(X_RE) - 7.0))
            L_box = min(L_box_RE / pr["rho_i0_RE"], 22.0 * L0_loc)
            ell_h = min(2.0 / pr["rho_i0_RE"], 0.22 * L_box)
            zh = 0.52 * L_box

            d1_set = ([0.0, 0.15] if fast_mode else [0.0, 0.08, 0.15, 0.25]) if model_id == "A" else [0.15]
            for d1 in d1_set:
                jy0 = b_weak1_scalar(1e-3, d1, d2_loc, tau_x) / 1e-3
                Leff_rho = 1.0 / jy0
                l1_arr = np.empty(len(ah_grid)); l2_arr = np.empty(len(ah_grid)); lm_arr = np.empty(len(ah_grid))
                Cd_0 = 0.0; Cd_25 = 0.0
                r_m1 = r_m2 = r_mhd = None
                kap_25 = 0.0; Leff_h_25 = Leff_rho; fc_25 = 1.0

                for ia, ah in enumerate(ah_grid):
                    mt = assemble_2d_matrices(delta1=d1, delta2=d2_loc, tau=tau_x, bz0=bz0, alpha_h=ah,
                                              L_zeta=L_box, zeta_h=zh, ell_h=ell_h, Nx=14, Nz=10,
                                              n_fl_a=96, n_fl_q=48, n_xi_z=96, n_zeta_eq=7, n_v=14, Nt_orb=100,
                                              beta_dip=beta_dip)
                    kp_t, Le_t, _ = kappa_eff_at_Cd_peak(mt)
                    fc_t = f_cons_fn(kp_t)
                    e1 = eval_from_matrices(mt, f_cons=1.0)
                    e2 = eval_from_matrices(mt, f_cons=fc_t)
                    em = eval_from_matrices(mt, f_cons=fc_t, gamma_eff_override=5.0/3.0)
                    l1_arr[ia] = e1["lam_min"]; l2_arr[ia] = e2["lam_min"]; lm_arr[ia] = em["lam_min"]
                    if ah == 0.0:
                        Cd_0 = e1["Cd_max"]
                    if abs(ah - 2.5) < 1e-6:
                        r_m1, r_m2, r_mhd = e1, e2, em
                        Cd_25 = e2["Cd_max"]
                        kap_25, Leff_h_25, fc_25 = float(kp_t), float(Le_t), fc_t

                def interp_zero(y_arr):
                    if y_arr[0] <= 0.0:
                        return 0.0
                    for j in range(1, len(y_arr)):
                        if y_arr[j] <= 0.0:
                            t_z = y_arr[j-1] / (y_arr[j-1] - y_arr[j])
                            return float(ah_grid[j-1] + t_z * (ah_grid[j] - ah_grid[j-1]))
                    return None

                ac1 = interp_zero(l1_arr)
                ac2 = interp_zero(l2_arr)
                ac_mhd = interp_zero(lm_arr)
                eig1 = reconstruct_2d_eigenmode(r_m1, 14, 10)
                eig2 = reconstruct_2d_eigenmode(r_m2, 14, 10)
                g1 = invert_gamma_kin(-r_m1["lam_min"], eig1["kx_eff"], Leff_h_25, kap_25, tau_x, D_fit)
                g2 = invert_gamma_kin(-r_m2["lam_min"], eig2["kx_eff"], Leff_h_25, kap_25, tau_x, D_fit)
                t_grow_s = (1.0 / (g2 * pr["Omega_i0"])) if g2 > 1e-7 else None
                t_grow_M1 = (1.0 / (g1 * pr["Omega_i0"])) if g1 > 1e-7 else None

                row = {
                    "X_RE": X_RE, "delta1": d1, "B0_nT": pr["B0_nT"], "Bz_nT": pr["Bz_nT"],
                    "bz0": bz0, "L_dip_RE": L_dip_RE, "beta_dip": beta_dip,
                    "Ti_keV": pr["Ti_keV"], "tau": tau_x, "rho_i0_km": pr["rho_i0_km"],
                    "Omega_i0": pr["Omega_i0"], "L_iso_Sch_rho": L_iso_Sch_rho,
                    "delta2_loc": d2_loc, "L_eff_rho": Leff_rho, "L_eff_km": Leff_rho * pr["rho_i0_km"],
                    "kappa_eff": kap_25, "f_cons": fc_25, "Cd_0": Cd_0, "Cd_a25": Cd_25,
                    "alpha_crit_M1": ac1, "alpha_crit_M2": ac2, "alpha_crit_MHD": ac_mhd,
                    "lam_M1_a25": r_m1["lam_min"], "lam_M2_a25": r_m2["lam_min"], "lam_MHD_a25": r_mhd["lam_min"],
                    "gamma_M1_a25": g1, "gamma_M2_a25": g2,
                    "tau_grow_M1_s": t_grow_M1, "tau_grow_M2_s": t_grow_s,
                    "gamma_M2_over_Ozn": g2 / max(bz0, 1e-6),
                }
                tail_results[model_key].append(row)
                s1 = f"{ac1:6.2f}" if ac1 is not None else "  >5.0"
                s2 = f"{ac2:6.2f}" if ac2 is not None else "  >5.0"
                tg = f"{t_grow_s:8.1f}" if (t_grow_s is not None and t_grow_s < 1e5) else "     inf"
                print(f"{X_RE:6.1f} {pr['B0_nT']:5.1f} {pr['Bz_nT']:5.2f} {bz0:6.3f} {L_dip_RE:5.1f} {L_iso_Sch_rho:6.1f} | {d1:4.2f} {Leff_rho:6.2f} {kap_25:5.2f} {Cd_0:5.2f} {Cd_25:5.2f} {s1} {s2} {g2:7.4f} {tg}")

    # Part 7B: Late-Growth-Phase Thinned Ion-Scale Embedded OTCS (L_H_ref = 0.22 & 0.13 R_E -> L_eff ~ 2.8-4.4 rho_i ~ 650-1500 km, Runov+2006)
    print("\n--- Part 7B: Late-Growth-Phase Thinned Embedded OTCS (Model A, alpha=2.5) ---")
    print(f"{'L_H0':>5} {'X_RE':>6} {'d1':>4} {'d2':>5} {'Leff/r':>6} {'Leff_km':>7} {'kap':>5} {'Cd':>5} {'lam_M1':>9} {'t_M1(s)':>8} {'lam_M2':>9} {'g_M2':>7} {'t_M2(s)':>8} {'g/Ozn':>6}")
    LH_list = [0.13] if fast_mode else [0.22, 0.13]
    for LH0 in LH_list:
        for d1 in [0.10, 0.15]:
            for X_RE in X_run:
                pr = empirical_magnetotail_profile(X_RE, model="A", growth_phase=True)
                pr_m = empirical_magnetotail_profile(X_RE + 0.5, model="A", growth_phase=True)
                pr_p = empirical_magnetotail_profile(X_RE - 0.5, model="A", growth_phase=True)
                beta_dip = math.log(pr_m["Bz_nT"] / pr_p["Bz_nT"]) * pr["rho_i0_RE"]
                L_H_RE = LH0 * (abs(X_RE) / 20.0) ** 0.5
                d2_loc = min(0.38, pr["rho_i0_RE"] / L_H_RE)
                L0_loc = 1.0 / d2_loc
                bz0 = pr["bz_ratio"]; tau_x = pr["tau"]
                L_box_RE = min(10.0, max(5.0, abs(X_RE) - 7.0))
                L_box = min(L_box_RE / pr["rho_i0_RE"], 24.0 * L0_loc)
                ell_h = min(2.0 / pr["rho_i0_RE"], 0.22 * L_box); zh = 0.52 * L_box
                jy0 = b_weak1_scalar(1e-3, d1, d2_loc, tau_x) / 1e-3
                Leff_rho = 1.0 / jy0
                mt = assemble_2d_matrices(delta1=d1, delta2=d2_loc, tau=tau_x, bz0=bz0, alpha_h=2.5,
                                          L_zeta=L_box, zeta_h=zh, ell_h=ell_h, Nx=14, Nz=10,
                                          n_fl_a=96, n_fl_q=48, n_xi_z=96, n_zeta_eq=7, n_v=14, Nt_orb=100, beta_dip=beta_dip)
                kp_r, Le_r, _ = kappa_eff_at_Cd_peak(mt)
                fc_r = f_cons_fn(kp_r)
                e1 = eval_from_matrices(mt, f_cons=1.0); e2 = eval_from_matrices(mt, f_cons=fc_r)
                eg1 = reconstruct_2d_eigenmode(e1, 14, 10); eg2 = reconstruct_2d_eigenmode(e2, 14, 10)
                g1 = invert_gamma_kin(-e1["lam_min"], eg1["kx_eff"], Le_r, kp_r, tau_x, D_fit)
                g2 = invert_gamma_kin(-e2["lam_min"], eg2["kx_eff"], Le_r, kp_r, tau_x, D_fit)
                t1 = 1.0 / (g1 * pr["Omega_i0"]) if g1 > 1e-7 else None
                t2 = 1.0 / (g2 * pr["Omega_i0"]) if g2 > 1e-7 else None
                tail_results["model_A_thin_onset"].append({
                    "L_H0_RE": LH0, "X_RE": X_RE, "delta1": d1, "delta2_loc": d2_loc,
                    "L_eff_rho": Leff_rho, "L_eff_km": Leff_rho * pr["rho_i0_km"],
                    "kappa_eff": float(kp_r), "f_cons": fc_r, "Cd_a25": e2["Cd_max"],
                    "lam_M1_a25": e1["lam_min"], "gamma_M1_a25": g1, "tau_grow_M1_s": t1,
                    "lam_M2_a25": e2["lam_min"], "gamma_M2_a25": g2, "tau_grow_M2_s": t2,
                    "gamma_M2_over_Ozn": g2 / max(bz0, 1e-6),
                })
                s1 = f"{t1:8.1f}" if (t1 is not None and t1 < 1e5) else "     inf"
                s2 = f"{t2:8.1f}" if (t2 is not None and t2 < 1e5) else "     inf"
                print(f"{LH0:5.2f} {X_RE:6.1f} {d1:4.2f} {d2_loc:5.2f} {Leff_rho:6.2f} {Leff_rho*pr['rho_i0_km']:7.0f} {kp_r:5.2f} {e2['Cd_max']:5.2f} {e1['lam_min']:+9.5f} {s1} {e2['lam_min']:+9.5f} {g2:7.4f} {s2} {g2/bz0:6.2f}")

    # Dipolar-gradient ablation check
    print("\n--- Dipolar-Gradient Ablation (Model A, d1=0.15, alpha=2.5) ---")
    ab_X = [-12.0, -25.0] if fast_mode else [-12.0, -20.0, -30.0]
    for X_RE in ab_X:
        r_dip = [r for r in tail_results["model_A_growth"] if r["X_RE"] == X_RE and abs(r["delta1"] - 0.15) < 1e-6][0]
        pr = empirical_magnetotail_profile(X_RE, model="A", growth_phase=True)
        d2_loc = r_dip["delta2_loc"]; L0_loc = 1.0 / d2_loc
        L_box_RE = min(10.0, max(5.0, abs(X_RE) - 7.0))
        L_box = min(L_box_RE / pr["rho_i0_RE"], 22.0 * L0_loc)
        ell_h = min(2.0 / pr["rho_i0_RE"], 0.22 * L_box); zh = 0.52 * L_box
        mt0 = assemble_2d_matrices(delta1=0.15, delta2=d2_loc, tau=pr["tau"], bz0=pr["bz_ratio"], alpha_h=2.5,
                                   L_zeta=L_box, zeta_h=zh, ell_h=ell_h, Nx=14, Nz=10,
                                   n_fl_a=96, n_fl_q=48, n_xi_z=96, n_zeta_eq=7, n_v=14, Nt_orb=100, beta_dip=0.0)
        kp0, _, _ = kappa_eff_at_Cd_peak(mt0)
        e2_0 = eval_from_matrices(mt0, f_cons=f_cons_fn(kp0))
        tail_results["dipolar_ablation"].append({
            "X_RE": X_RE, "Cd_with_dip": r_dip["Cd_a25"], "lam_M2_with_dip": r_dip["lam_M2_a25"],
            "Cd_no_dip": e2_0["Cd_max"], "lam_M2_no_dip": e2_0["lam_min"],
        })
        print(f"  X={X_RE:5.1f} R_E: with beta_dip Cd={r_dip['Cd_a25']:.3f}, lam_M2={r_dip['lam_M2_a25']:+.5f}  vs  uniform Bz Cd={e2_0['Cd_max']:.3f}, lam_M2={e2_0['lam_min']:+.5f}")

    out["part7_magnetotail_test"] = tail_results
    out["total_elapsed_s"] = time.time() - t_start

    json_name = "results_pc006656_fast.json" if fast_mode else "results_pc006656.json"
    json_path = os.path.join(HERE, json_name)
    with open(json_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nALL 7 PARTS COMPLETE ({out['mode']}) in {out['total_elapsed_s']:.1f}s -> {json_path}")

    if not fast_mode:
        import make_figures
        make_figures.make_all_figures(json_path, os.path.join(HERE, "figures"))


if __name__ == "__main__":
    main()
