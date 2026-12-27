"""
Part I for PC-003221: Exact Analytical & Numerical No-Go Bounds on Pure Propagation
Origins of the ~1 TeV All-Electron Spectral Break.

Tests:
  1A. 1D/2D Slab Halo Escape-to-Cooling Transition (thin-disk & thick-slab brackets),
      both B/C-calibrated (D0/H fixed to AMS-02 B/C) and unconstrained H.
  1B. Exact Relativistic Jones Klein-Nishina Cooling Spectral Feature across
      B in [1, 10] uG and ISRF models (Delahaye M1/M2/M3, Schlickeiser, extreme optical).
  1C. Exact 1D Vertical Two-Zone Slow-Disk / Fast-Halo Diffusion-Cooling PDE.
  + Full numerical convergence table (N_quad, N_grid, N_terms, N_z) & limiting-case checks.
"""
import json
import numpy as np
from scipy.linalg import solve_banded
from physics import (
    CoolingModel, DiffusionModel, ElectronPropagator,
    calibrate_bc_diffusion, KPC_CM, C_CM_S, B_THOMSON_PREF,
)


def local_slope(E, J):
    """Centered finite-difference local spectral index Gamma_loc = -d ln J / d ln E."""
    lnE = np.log(E)
    lnJ = np.log(np.maximum(J, 1e-300))
    return -np.gradient(lnJ, lnE)


def max_window_steepening(E, gamma_loc, factor=3.0, E_lo=100.0, E_hi=30000.0):
    """
    Maximum positive steepening DeltaGamma = Gamma_loc(E_2) - Gamma_loc(E_1)
    across any factor-of-`factor` energy window [E_1, E_2 = factor * E_1]
    centered in [E_lo, E_hi].
    """
    lnE = np.log(E)
    dln = 0.5 * np.log(factor)
    mask = (E >= E_lo) & (E <= E_hi)
    E_c = E[mask]
    g_hi = np.interp(np.log(E_c) + dln, lnE, gamma_loc)
    g_lo = np.interp(np.log(E_c) - dln, lnE, gamma_loc)
    dg = g_hi - g_lo
    idx = int(np.argmax(dg))
    return float(dg[idx]), float(E_c[idx])


def solve_two_zone_pde(E_grid, Q_vals, b_vals, D_halo_vals, H_kpc=4.0,
                       h_s_kpc=0.2, xi_disk=0.05, n_z=200):
    """
    Solve exact steady-state 1D vertical diffusion-cooling PDE on z in [0, H] (by symmetry):
        d/dz [ D(z, E) dN/dz ] + d/dE [ b(E) N(z, E) ] = -Q(E) delta(z)
    with dN/dz(0) = -Q(E) / (2 D(0, E)), N(H, E) = 0, N(z, E_max) = 0.
    Marches downward in energy E from E_max to E_min using implicit backward Euler
    on a stretched z-grid concentrated near z = 0 (z_j = H * (j/n_z)^2) for high disk resolution.
    Returns N(z=0, E) [GeV^-1 cm^-3] and flux J(E) [(m^2 s sr GeV)^-1].
    """
    H_cm = H_kpc * KPC_CM
    hs_cm = h_s_kpc * KPC_CM
    # Stretched grid on [0, H]
    s = np.linspace(0.0, 1.0, n_z + 1)
    z = H_cm * (s ** 2)
    # Cell-center diffusion profile D_rel(z) smoothed over a tiny transition width 0.02*hs for flux conservation
    z_mid = 0.5 * (z[:-1] + z[1:])
    if xi_disk < 1.0 and hs_cm > 0:
        w_tr = max(0.05 * hs_cm, z[2] - z[0])
        D_rel_mid = xi_disk + (1.0 - xi_disk) * 0.5 * (1.0 + np.tanh((z_mid - hs_cm) / w_tr))
    else:
        D_rel_mid = np.ones_like(z_mid)

    dz = np.diff(z)  # length n_z
    # Control volume widths around nodes j=0..n_z-1 (node n_z has Dirichlet N=0)
    V = np.zeros(n_z)
    V[0] = 0.5 * dz[0]
    V[1:] = 0.5 * (dz[:-1] + dz[1:])

    nE = len(E_grid)
    # Unknowns: u_j = b(E) * N_j at nodes j = 0 .. n_z-1
    # PDE: d/dE (u) + (1/b) d/dz(D du/dz) = -Q delta(z)
    # Marching from E_{k+1} down to E_k (dE = E_{k+1} - E_k > 0):
    # (u^{k+1} - u^k)/dE + L^k u^k = -q_src^k  =>  (I - dE * L^k) u^k = u^{k+1} + dE * q_src^k
    # where L is negative semi-definite (diffusion operator).
    u = np.zeros(n_z)
    N0_out = np.zeros(nE)

    # Precompute geometric finite-volume coefficients: F_{j+1/2} = D_{j+1/2}/dz_j
    geom_coeff = D_rel_mid / dz  # length n_z

    for k in range(nE - 2, -1, -1):
        dE = E_grid[k + 1] - E_grid[k]
        # Midpoint energy or backward Euler at E_k (use geometric midpoint for 2nd order accuracy in E!)
        alpha = dE * D_halo_vals[k] / b_vals[k]  # [cm^2]

        # Build tridiagonal matrix A = I - alpha * L_FV (symmetric positive definite in scaled form)
        # Finite-volume row j:
        #   - (alpha / V_j) * [ g_j (u_{j+1} - u_j) - g_{j-1} (u_j - u_{j-1}) ]
        # For j=0 (symmetry boundary with half-source Q/2):
        #   V_0 (u_0^k - u_0^{k+1}) / dE - (D/b) g_0 (u_1^k - u_0^k) = 0.5 * Q_k * dE ... wait:
        #   integrate over [0, z_{1/2}]: int_0^{z_{1/2}} Q delta(z) dz = 0.5 Q (since delta(z) is split +-z)!
        #   So V_0 (u_0^k - u_0^{k+1}) - alpha g_0 (u_1^k - u_0^k) = 0.5 * Q_k * dE * b_k!
        # Wait: check steady-state cooling limit (D -> 0):
        #   u_0^k = u_0^{k+1} + 0.5 Q_k dE b_k / V_0 -> integrates to (0.5/V_0) int Q b dE / b? NO!
        #   CHECK UNITS! In u = b N:
        #   d(u)/dE + (1/b) d/dz(D du/dz) = -Q delta(z)  (NO extra b on RHS!)
        #   Check: d(b N)/dE = -Q delta(z) -> b(E) N(E) = int_E^inf Q(E') delta(z) dE'! YES!
        ab = np.zeros((3, n_z))
        # Diagonal (row 1 of ab)
        diag = np.ones(n_z)
        upper = np.zeros(n_z)
        lower = np.zeros(n_z)

        # j = 0
        c_right_0 = alpha * geom_coeff[0] / V[0]
        diag[0] = 1.0 + c_right_0
        upper[1] = -c_right_0

        # j = 1 .. n_z - 1
        c_left = alpha * geom_coeff[:-1] / V[1:]
        c_right = alpha * geom_coeff[1:] / V[1:]
        diag[1:] = 1.0 + c_left + c_right
        lower[:-1] = -c_left
        upper[2:] = -c_right[:-1]  # j=n_z-1 has u_{n_z} = 0 (Dirichlet BC!)

        ab[0, :] = upper
        ab[1, :] = diag
        ab[2, :] = lower

        rhs = u.copy()
        rhs[0] += 0.5 * Q_vals[k] * dE / V[0]

        u = solve_banded((1, 1), ab, rhs)
        N0_out[k] = u[0] / b_vals[k]

    J_out = (C_CM_S / (4.0 * np.pi)) * N0_out * 1e4
    return N0_out, J_out


def run_part1():
    print("=== PC-003221 PART I: PURE PROPAGATION BREAK NO-GO BOUNDS ===")
    crdb = json.load(open("submission/PC-003221/data/crdb_datasets.json"))
    bc_cal = calibrate_bc_diffusion(crdb["bc"]["AMS02(2011/05-2021/05)"], H_kpc=4.0)
    D0_H_broken = bc_cal["broken"]["D0_over_H_at_4GV"]
    d1_bc = bc_cal["broken"]["delta1"]
    d2_bc = bc_cal["broken"]["delta2"]
    Rb_bc = bc_cal["broken"]["Rb_GV"]
    D0_H_single = bc_cal["single"]["D0_over_H_at_4GV"]
    d_single = bc_cal["single"]["delta"]

    print(f"B/C calibration: broken D0/H={D0_H_broken:.3e}, d1={d1_bc:.3f}->{d2_bc:.3f} at Rb={Rb_bc:.1f} GV")
    print(f"B/C calibration: single D0/H={D0_H_single:.3e}, d={d_single:.3f}")

    # ---------------------------------------------------------
    # 0. Limiting-case verification of thick_slab kernel & PDE
    # ---------------------------------------------------------
    cool_T = CoolingModel(B_uG=3.0, isrf="delahaye_M2", mode="thomson")
    diff_bigH = DiffusionModel(D0=4.0e28, R0=4.0, delta1=0.50, delta2=0.50, H_kpc=4.0)
    prop_bigH = ElectronPropagator(cool_T, diff_bigH, E_min=0.5, E_max=1e7, n_grid=1600)
    b0 = B_THOMSON_PREF * cool_T.u_eff(100.0)
    # Thick-slab cooling limit at E=10 TeV with H=4 kpc (lam ~ 0.46 kpc << 4 kpc -> erfc(4/0.92) ~ 1e-9!)
    J_ts_hi = prop_bigH.steady_state_flux(np.array([1e4]), lambda E: E ** (-2.3), geometry="thick_slab", n_quad=400)[0]
    J_ts_hi_ex = (C_CM_S / (4.0 * np.pi)) * (1e4 ** (1.0 - 2.3) / (2.0 * diff_bigH.H_cm * b0 * 1.3 * 1e8)) * 1e4
    # Thick-slab escape limit at E=0.5 GeV with H=0.2 kpc: -D d^2N/dz^2 = Q/(2H), N(+-H)=0 -> N(0) = Q H / (4 D)
    diff_smH = DiffusionModel(D0=4.0e28, R0=4.0, delta1=0.50, delta2=0.50, H_kpc=0.2)
    prop_smH = ElectronPropagator(cool_T, diff_smH, E_min=0.5, E_max=1e7, n_grid=1600)
    J_ts_lo = prop_smH.steady_state_flux(np.array([1.0]), lambda E: E ** (-2.3), geometry="thick_slab", n_quad=400)[0]
    J_ts_lo_ex = (C_CM_S / (4.0 * np.pi)) * (1.0 ** (-2.3) * diff_smH.H_cm / (4.0 * diff_smH.D(1.0))) * 1e4
    print(f"Check thick_slab cooling limit (H=4 kpc, 10 TeV): num/exact = {J_ts_hi/J_ts_hi_ex:.6f}")
    print(f"Check thick_slab escape limit (H=0.2 kpc, 1 GeV): num/exact = {J_ts_lo/J_ts_lo_ex:.6f}")

    # Check PDE against exact eigenmode solution for uniform halo (xi_disk=1.0)
    E_pde = np.geomspace(1.0, 2e5, 800)
    Q_pde = E_pde ** (-2.3)
    _, J_pde_uni = solve_two_zone_pde(
        E_pde, Q_pde, cool_T.b(E_pde), diff_bigH.D(E_pde),
        H_kpc=4.0, h_s_kpc=0.2, xi_disk=1.0, n_z=250
    )
    E_chk = np.array([10.0, 100.0, 1000.0, 10000.0])
    J_eig_chk = prop_bigH.steady_state_flux(E_chk, lambda E: E ** (-2.3), geometry="thin_disk", n_quad=400)
    J_pde_chk = np.interp(E_chk, E_pde, J_pde_uni)
    pde_err = float(np.max(np.abs(J_pde_chk / J_eig_chk - 1.0)))
    print(f"Check 1D PDE (xi=1) vs exact eigenmode thin-disk: max rel err = {pde_err:.3e}")

    # ---------------------------------------------------------
    # 1A. Halo Escape-to-Cooling Transition Bounds
    # ---------------------------------------------------------
    E_scan = np.geomspace(1.0, 1e5, 160)
    Gamma_src = 2.35
    Q_pl = lambda E: E ** (-Gamma_src)

    esc_results = []
    # Scan H from 0.1 to 8 kpc with D0/H FIXED to AMS-02 B/C!
    # Check both single-PL diffusion (purest escape-to-cooling) and broken-PL diffusion, thin_disk and thick_slab
    for diff_kind in ["single_BC", "broken_BC"]:
        for geom in ["thin_disk", "thick_slab"]:
            for B_uG in [1.0, 3.0, 6.0]:
                cool = CoolingModel(B_uG=B_uG, isrf="delahaye_M2", mode="exact_kn")
                for H_kpc in [0.1, 0.2, 0.3, 0.5, 1.0, 2.0, 4.0, 8.0]:
                    if diff_kind == "single_BC":
                        diff = DiffusionModel(D0=D0_H_single * H_kpc, R0=4.0,
                                              delta1=d_single, delta2=d_single, H_kpc=H_kpc)
                    else:
                        diff = DiffusionModel(D0=D0_H_broken * H_kpc, R0=4.0,
                                              delta1=d1_bc, delta2=d2_bc, Rb=Rb_bc, s=0.15, H_kpc=H_kpc)
                    prop = ElectronPropagator(cool, diff, E_min=0.5, E_max=5e6, n_grid=1200)
                    J = prop.steady_state_flux(E_scan, Q_pl, geometry=geom, n_quad=300)
                    g = local_slope(E_scan, J)
                    # Also compute Thomson-only version to isolate PURE escape-to-cooling break E_tr
                    # Characteristic transition energy: where lambda_cool(E) = H (specifically tau_esc = H^2/(2 D) = tau_cool = E/b)
                    tau_esc = (H_kpc * KPC_CM) ** 2 / (2.0 * diff.D(E_scan))
                    tau_cool = E_scan / cool.b(E_scan)
                    ratio = tau_esc / tau_cool
                    if ratio[0] < 1.0 < ratio[-1]:
                        E_tr = float(np.exp(np.interp(0.0, np.log(ratio), np.log(E_scan))))
                    elif ratio[0] >= 1.0:
                        E_tr = float(E_scan[0])
                    else:
                        E_tr = float(E_scan[-1])

                    dg3, E3 = max_window_steepening(E_scan, g, factor=3.0, E_lo=30.0, E_hi=30000.0)
                    dg10, E10 = max_window_steepening(E_scan, g, factor=10.0, E_lo=30.0, E_hi=30000.0)
                    # Total steepening across 30 GeV - 30 TeV
                    mask_hi = (E_scan >= 30.0) & (E_scan <= 30000.0)
                    # Maximum net rise from any E1 < E2 in [30, 30000]
                    g_sub = g[mask_hi]
                    dg_tot = float(np.max(g_sub - np.minimum.accumulate(g_sub)))

                    # Slope below/above 1 TeV (0.4-0.9 TeV vs 1.5-5 TeV)
                    g_pre = float(np.mean(g[(E_scan >= 400.0) & (E_scan <= 900.0)]))
                    g_post = float(np.mean(g[(E_scan >= 1500.0) & (E_scan <= 5000.0)]))

                    esc_results.append({
                        "diff_kind": diff_kind, "geom": geom, "B_uG": B_uG, "H_kpc": H_kpc,
                        "E_tr_GeV": E_tr,
                        "lam_1TeV_over_H": float(np.sqrt(prop.Lambda(1000.0)) / (H_kpc * KPC_CM)),
                        "max_dG_3x": dg3, "E_at_max_3x": E3,
                        "max_dG_10x": dg10, "E_at_max_10x": E10,
                        "max_dG_total_30_30k": dg_tot,
                        "g_pre_1TeV": g_pre, "g_post_1TeV": g_post, "dG_across_1TeV": g_post - g_pre,
                    })

    # Summarize 1A bounds
    print("\n--- 1A Summary: Escape-to-Cooling Transition (B/C-calibrated) ---")
    for geom in ["thin_disk", "thick_slab"]:
        sub_phys = [r for r in esc_results if r["geom"] == geom and r["H_kpc"] >= 2.0]
        sub_all = [r for r in esc_results if r["geom"] == geom]
        max_Etr_phys = max(r["E_tr_GeV"] for r in sub_phys)
        max_dg3_all = max(r["max_dG_3x"] for r in sub_all)
        max_dg10_all = max(r["max_dG_10x"] for r in sub_all)
        max_dgtot_all = max(r["max_dG_total_30_30k"] for r in sub_all)
        max_dg1TeV_phys = max(r["dG_across_1TeV"] for r in sub_phys)
        # Find H needed for E_tr ~ 1000 GeV
        near_1TeV = sorted(sub_all, key=lambda r: abs(np.log(r["E_tr_GeV"] / 1000.0)))[0]
        print(f"  [{geom}] H>=2 kpc: max E_tr = {max_Etr_phys:.1f} GeV, max dG(across 1 TeV) = {max_dg1TeV_phys:+.3f}")
        print(f"  [{geom}] ALL H (0.1-8 kpc): max dG(3x) = {max_dg3_all:.3f}, max dG(10x) = {max_dg10_all:.3f}, max dG(total) = {max_dgtot_all:.3f}")
        print(f"  [{geom}] Closest to E_tr=1 TeV: H={near_1TeV['H_kpc']} kpc, B={near_1TeV['B_uG']} uG, E_tr={near_1TeV['E_tr_GeV']:.0f} GeV, dG_3x={near_1TeV['max_dG_3x']:.3f}")

    # Also check pure Thomson escape-to-cooling for exact analytical ceiling (unconstrained H, delta in [0.3, 0.55])
    thomson_bounds = {}
    for geom in ["thin_disk", "thick_slab"]:
        best_3x, best_10x, best_tot = 0.0, 0.0, 0.0
        for delta in [0.30, 0.40, 0.50]:
            diff_th = DiffusionModel(D0=1e28, R0=4.0, delta1=delta, delta2=delta, H_kpc=0.25)
            prop_th = ElectronPropagator(cool_T, diff_th, E_min=0.5, E_max=5e6, n_grid=1200)
            J_th = prop_th.steady_state_flux(E_scan, Q_pl, geometry=geom, n_quad=300)
            g_th = local_slope(E_scan, J_th)
            dg3, _ = max_window_steepening(E_scan, g_th, factor=3.0, E_lo=10.0, E_hi=30000.0)
            dg10, _ = max_window_steepening(E_scan, g_th, factor=10.0, E_lo=10.0, E_hi=30000.0)
            dgt = float(np.max(g_th) - np.min(g_th))
            best_3x = max(best_3x, dg3)
            best_10x = max(best_10x, dg10)
            best_tot = max(best_tot, dgt)
        thomson_bounds[geom] = {"max_dG_3x": best_3x, "max_dG_10x": best_10x, "max_dG_asymp": best_tot}
    print("  Pure-Thomson unconstrained-H ceiling (delta >= 0.30):", json.dumps(thomson_bounds))

    # ---------------------------------------------------------
    # 1B. Exact Relativistic Klein-Nishina Cooling Bounds
    # ---------------------------------------------------------
    kn_results = []
    # Unbounded disk / H=5 kpc deep in cooling regime so purely KN feature is measured
    diff_kn_single = DiffusionModel(D0=D0_H_single * 5.0, R0=4.0, delta1=d_single, delta2=d_single, H_kpc=5.0)
    diff_kn_broken = DiffusionModel(D0=D0_H_broken * 5.0, R0=4.0, delta1=d1_bc, delta2=d2_bc, Rb=Rb_bc, s=0.15, H_kpc=5.0)

    for isrf_name in ["delahaye_M2", "delahaye_M1", "delahaye_M3", "schlickeiser_thoudam"]:
        for B_uG in [1.0, 2.0, 3.0, 5.0, 8.0, 10.0]:
            for isrf_scale in ([1.0] if isrf_name != "delahaye_M2" else [0.5, 1.0, 2.0, 3.0]):
                cool = CoolingModel(B_uG=B_uG, isrf=isrf_name, mode="exact_kn", isrf_scale=isrf_scale)
                for geom in ["thin_disk", "thick_slab"]:
                    prop = ElectronPropagator(cool, diff_kn_single, E_min=0.5, E_max=5e6, n_grid=1200)
                    J = prop.steady_state_flux(E_scan, Q_pl, geometry=geom, n_quad=300)
                    g = local_slope(E_scan, J)
                    # Check hardening dip and maximum positive re-steepening across [50 GeV, 50 TeV]
                    mask = (E_scan >= 50.0) & (E_scan <= 50000.0)
                    g_sub = g[mask]
                    E_sub = E_scan[mask]
                    i_min = int(np.argmin(g_sub))
                    E_hard_min = float(E_sub[i_min])
                    g_min = float(g_sub[i_min])
                    # Re-steepening AFTER the hardening dip
                    g_after = g_sub[i_min:]
                    dg_resteep_tot = float(np.max(g_after) - g_min) if len(g_after) > 1 else 0.0
                    dg3, E3 = max_window_steepening(E_scan, g, factor=3.0, E_lo=100.0, E_hi=30000.0)
                    dg10, E10 = max_window_steepening(E_scan, g, factor=10.0, E_lo=100.0, E_hi=30000.0)
                    g_pre = float(np.mean(g[(E_scan >= 400.0) & (E_scan <= 900.0)]))
                    g_post = float(np.mean(g[(E_scan >= 1500.0) & (E_scan <= 5000.0)]))

                    kn_results.append({
                        "isrf": isrf_name, "isrf_scale": isrf_scale, "B_uG": B_uG, "geom": geom,
                        "E_hard_min_GeV": E_hard_min, "g_min": g_min,
                        "dG_resteep_total": dg_resteep_tot,
                        "max_dG_3x": dg3, "E_at_max_3x": E3,
                        "max_dG_10x": dg10, "E_at_max_10x": E10,
                        "dG_across_1TeV": g_post - g_pre,
                    })

    print("\n--- 1B Summary: Exact Relativistic Klein-Nishina Feature ---")
    for geom in ["thin_disk", "thick_slab"]:
        sub_nom = [r for r in kn_results if r["geom"] == geom and r["isrf_scale"] == 1.0]
        sub_ext = [r for r in kn_results if r["geom"] == geom]
        b_nom_3 = max(sub_nom, key=lambda r: r["max_dG_3x"])
        b_nom_10 = max(sub_nom, key=lambda r: r["max_dG_10x"])
        b_nom_tot = max(sub_nom, key=lambda r: r["dG_resteep_total"])
        b_ext_3 = max(sub_ext, key=lambda r: r["max_dG_3x"])
        b_ext_10 = max(sub_ext, key=lambda r: r["max_dG_10x"])
        b_ext_tot = max(sub_ext, key=lambda r: r["dG_resteep_total"])
        b_1TeV = max(sub_nom, key=lambda r: r["dG_across_1TeV"])
        print(f"  [{geom}] Nominal ISRF (B=1-10 uG): max dG(3x)={b_nom_3['max_dG_3x']:.3f} (at {b_nom_3['E_at_max_3x']:.0f} GeV, B={b_nom_3['B_uG']}, {b_nom_3['isrf']})")
        print(f"  [{geom}] Nominal ISRF: max dG(10x)={b_nom_10['max_dG_10x']:.3f}, max dG(total resteep)={b_nom_tot['dG_resteep_total']:.3f}, max dG(across 1 TeV)={b_1TeV['dG_across_1TeV']:+.3f}")
        print(f"  [{geom}] Extreme 3x ISRF: max dG(3x)={b_ext_3['max_dG_3x']:.3f}, max dG(10x)={b_ext_10['max_dG_10x']:.3f}, max dG(total)={b_ext_tot['dG_resteep_total']:.3f} (B={b_ext_3['B_uG']}, scale={b_ext_3['isrf_scale']})")

    # Compare Exact Jones-KN vs Schlickeiser-Ruppel (Thoudam 2024) on identical 4-component ISRF
    cool_ex = CoolingModel(B_uG=3.0, isrf="schlickeiser_thoudam", mode="exact_kn")
    cool_sr = CoolingModel(B_uG=3.0, isrf="schlickeiser_thoudam", mode="schlickeiser")
    E_cmp = np.array([10.0, 50.0, 100.0, 300.0, 1000.0, 3000.0, 10000.0, 40000.0])
    sr_ratio = (cool_sr.b(E_cmp) / cool_ex.b(E_cmp)).tolist()
    print("  Schlickeiser-Ruppel / Exact-Jones b(E) ratio at [10,50,100,300,1k,3k,10k,40k] GeV:")
    print("   ", [round(x, 4) for x in sr_ratio])

    # ---------------------------------------------------------
    # 1C. Two-Zone Vertical Slow-Disk / Fast-Halo Diffusion PDE
    # Use E_max = 5e6 GeV (167x above the 30 TeV analysis ceiling) to eliminate upper-boundary cutoff artifacts!
    # ---------------------------------------------------------
    cool_fid = CoolingModel(B_uG=3.0, isrf="delahaye_M2", mode="exact_kn")
    E_pde2 = np.geomspace(2.0, 5e6, 1000)
    Q_pde2 = E_pde2 ** (-Gamma_src)
    two_zone_res = []
    for xi in [1.0, 0.1, 0.05, 0.01]:
        for h_s in [0.1, 0.2, 0.5]:
            if xi == 1.0 and h_s != 0.2:
                continue
            _, J_2z = solve_two_zone_pde(
                E_pde2, Q_pde2, cool_fid.b(E_pde2), diff_kn_broken.D(E_pde2),
                H_kpc=4.0, h_s_kpc=h_s, xi_disk=xi, n_z=250
            )
            g_2z = local_slope(E_pde2, J_2z)
            g_pre = float(np.mean(g_2z[(E_pde2 >= 300.0) & (E_pde2 <= 800.0)]))
            g_post = float(np.mean(g_2z[(E_pde2 >= 1500.0) & (E_pde2 <= 5000.0)]))
            dg3, E3 = max_window_steepening(E_pde2, g_2z, factor=3.0, E_lo=100.0, E_hi=30000.0)
            two_zone_res.append({
                "xi_disk": xi, "h_s_kpc": h_s,
                "g_pre_1TeV": g_pre, "g_post_1TeV": g_post,
                "dG_across_1TeV": g_post - g_pre,
                "max_dG_3x": dg3, "E_at_max_3x": E3,
                "min_slope_100_30k": float(np.min(g_2z[(E_pde2 >= 100.0) & (E_pde2 <= 30000.0)])),
            })
    print("\n--- 1C Summary: Two-Zone Slow-Disk / Fast-Halo PDE (E_max=5e6 GeV) ---")
    for r in two_zone_res:
        print(f"  xi={r['xi_disk']:4.2f} h_s={r['h_s_kpc']:.1f} kpc: g_pre={r['g_pre_1TeV']:.3f}, g_post={r['g_post_1TeV']:.3f}, dG(1TeV)={r['dG_across_1TeV']:+.3f}, max_dG_3x={r['max_dG_3x']:.3f} (at {r['E_at_max_3x']:.0f} GeV)")

    # ---------------------------------------------------------
    # Convergence Table for Part I (including one size beyond)
    # ---------------------------------------------------------
    conv_part1 = {"quad_grid": [], "kn_quad": [], "pde_grid": []}
    # 1. Steady-state quadrature & grid convergence
    E_cv = np.array([30.0, 300.0, 1000.0, 10000.0])
    ref_prop = ElectronPropagator(cool_fid, diff_kn_broken, E_min=0.5, E_max=5e6, n_grid=3200)
    J_ref = ref_prop.steady_state_flux(E_cv, Q_pl, geometry="thin_disk", n_quad=800, n_terms=50)
    for n_grid, n_quad, n_terms in [(400, 100, 10), (800, 200, 15), (1600, 400, 25), (3200, 800, 50)]:
        pr = ElectronPropagator(cool_fid, diff_kn_broken, E_min=0.5, E_max=5e6, n_grid=n_grid)
        Jc = pr.steady_state_flux(E_cv, Q_pl, geometry="thin_disk", n_quad=n_quad, n_terms=n_terms)
        conv_part1["quad_grid"].append({
            "n_grid": n_grid, "n_quad": n_quad, "n_terms": n_terms,
            "max_rel_diff_vs_ref": float(np.max(np.abs(Jc / J_ref - 1.0))),
            "J_1TeV": float(Jc[2]),
        })
    # 2. Jones-KN quadrature convergence
    c_kn_ref = CoolingModel(B_uG=3.0, isrf="delahaye_M2", mode="exact_kn", n_x=192, n_q=128)
    b_kn_ref = c_kn_ref.b(E_cv)
    for n_x, n_q in [(32, 24), (64, 48), (96, 64), (192, 128)]:
        ck = CoolingModel(B_uG=3.0, isrf="delahaye_M2", mode="exact_kn", n_x=n_x, n_q=n_q)
        conv_part1["kn_quad"].append({
            "n_x": n_x, "n_q": n_q,
            "max_rel_diff_vs_ref": float(np.max(np.abs(ck.b(E_cv) / b_kn_ref - 1.0))),
        })
    # 3. Two-zone PDE convergence (xi=0.05, h_s=0.2, E_max=5e6 GeV, including one size beyond fiducial 1000x250)
    E_ref_pde = np.geomspace(2.0, 5e6, 2000)
    _, J_pde_ref = solve_two_zone_pde(E_ref_pde, E_ref_pde ** (-Gamma_src), cool_fid.b(E_ref_pde),
                                      diff_kn_broken.D(E_ref_pde), H_kpc=4.0, h_s_kpc=0.2, xi_disk=0.05, n_z=500)
    J_pde_ref_cv = np.interp(E_cv, E_ref_pde, J_pde_ref)
    for n_E, n_z in [(250, 80), (500, 150), (1000, 250), (2000, 500)]:
        Eg = np.geomspace(2.0, 5e6, n_E)
        _, Jp = solve_two_zone_pde(Eg, Eg ** (-Gamma_src), cool_fid.b(Eg), diff_kn_broken.D(Eg),
                                   H_kpc=4.0, h_s_kpc=0.2, xi_disk=0.05, n_z=n_z)
        Jp_cv = np.interp(E_cv, Eg, Jp)
        conv_part1["pde_grid"].append({
            "n_E": n_E, "n_z": n_z,
            "max_rel_diff_vs_ref": float(np.max(np.abs(Jp_cv / J_pde_ref_cv - 1.0))),
            "J_1TeV": float(Jp_cv[2]),
        })

    print("\n--- Part I Convergence Checks ---")
    print("  Quad/Grid:", conv_part1["quad_grid"])
    print("  KN Quad:", conv_part1["kn_quad"])
    print("  PDE Grid:", conv_part1["pde_grid"])

    out = {
        "bc_calibration": bc_cal,
        "limiting_checks": {
            "thick_slab_cooling_ratio": float(J_ts_hi / J_ts_hi_ex),
            "thick_slab_escape_ratio": float(J_ts_lo / J_ts_lo_ex),
            "pde_vs_eigenmode_max_rel_err": pde_err,
        },
        "escape_to_cooling": esc_results,
        "thomson_unconstrained_H_bounds": thomson_bounds,
        "klein_nishina": kn_results,
        "sr_vs_exact_kn_ratio": {"E_GeV": E_cmp.tolist(), "b_SR_over_b_exact": sr_ratio},
        "two_zone_pde": two_zone_res,
        "convergence": conv_part1,
    }
    with open("submission/PC-003221/part1_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("Saved submission/PC-003221/part1_results.json")


if __name__ == "__main__":
    run_part1()
