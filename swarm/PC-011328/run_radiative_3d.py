"""Production solver for the broken-phase sphaleron fluctuation determinant
in the radiative 3D SU(2)-Higgs EFT (PC-011328).

Computes, with zero double counting of the gauge-loop cubic term:
  - Full LO radiative sphaleron profile, action decomposition, and Derrick check.
  - Zero-mode prefactors (N_tr, (NV)_rot) and negative mode omega_-.
  - Full 3D EFT (no A_0, fp_weight = -2.0) one-loop fluctuation determinant via
    Baacke-Junker per-K tadpole-subtracted partial-wave Riccati solver.
  - No-double-counting Scheme A (add-and-subtract cubic resummation),
    Scheme B (subtract homogeneous 3D 1-loop effective potential, tracking Re & Im
    from barrier/core tachyonic modes!), and comparison to tree-level EFT (for y < 0).
  - Exact parameter-free overdamped Langer-Kramers full rate ln(Gamma_tilde)
    and comparison to Annala-Rummukainen-Tenkanen (2506.04939) lattice fits,
    plus induced shift in the freeze-out curve y_f(x) and washout threshold x_bar!
"""

from __future__ import annotations

import json
from pathlib import Path
import time
import numpy as np
from scipy.integrate import simpson
from scipy.optimize import brentq

from bj_potentials import radiative_potential, radiative_v3, tree_potential
from sphaleron_solver import solve_sphaleron
from compute_det import (
    check_zero_and_negative_modes,
    compute_det,
    compute_zero_modes,
    homogeneous_1loop_3d_integral,
)

# Lattice fits from 2506.04939 figs/fixed_x_rate_*.pdf and 2508.09989 eq. (eq:fitSph)
LATTICE_FITS = {
    0.022: (334.0, 14.0, -47.9, 0.3, 7.5),   # (slope, slope_err, intercept, int_err, stat_shift)
    0.025: (377.0, 9.0, -42.1, 0.1, None),
    0.050: (163.0, 2.0, -18.9, 0.1, 10.0),
    0.150: (44.0, 0.0, -12.9, 0.2, 8.5),
}

# Non-perturbative y_f(x) linear fit from 2506.04939 fig:yc_yp_yf
def yf_lattice(x: float) -> float:
    return -5.65 * x + 0.164


# LO perturbative y_p(x) approximation (2506.04939 fig:yc_yp_yf / 2205.07238)
# Digitized/known values from 2506.04939 fig:yc_yp_yf for reference overlay:
#   x=0.018: yp~0.0275, x=0.022: yp~0.0245, x=0.025: yp~0.0223, x=0.030: yp~0.0200


def solve_one_point(
    x: float,
    y: float,
    mode: str = "rad",
    K_base: int = 45,
    K_slope: float = 7.0,
    nu_max: float = 10.0,
    n_nu: int = 22,
    R_max_override: float | None = None,
    check_spectrum: bool = False,
    prev_bg=None,
) -> tuple[object, dict]:
    if mode == "rad":
        pot, v3 = radiative_potential(x, y)
    elif mode == "tree":
        if y >= 0.0:
            raise ValueError("Tree potential requires y < 0")
        v3 = float(np.sqrt(-y / (2.0 * x)))
        pot = tree_potential(float(np.sqrt(8.0 * x)))
    else:
        raise ValueError(f"Unknown mode={mode}")

    phi0 = float(np.sqrt(2.0) * v3)
    m_H = float(np.sqrt(pot.m_H_sq))
    R_max = R_max_override if R_max_override is not None else float(np.clip(16.0 / max(m_H, 0.15), 28.0, 95.0))
    init_sol = None
    if prev_bg is not None and abs(prev_bg.R_max - R_max) < 1e-6:
        init_sol = (prev_bg.r_grid[1:], np.vstack([prev_bg.f[1:], prev_bg.fp[1:], prev_bg.H[1:], prev_bg.Hp[1:]]))

    bg = solve_sphaleron(pot, R_max=R_max, n_init=350, tol=1e-9, max_nodes=40000, init_sol=init_sol)

    # Exact Boltzmann action components (in physical 3D units):
    #   S_3D = (4*pi / g_eff^2) * S_tot = 2*sqrt(2)*pi*v_3 * S_tot = 2*pi*phi0 * S_tot
    scale_S = 2.0 * np.pi * phi0
    S_YM_phys = scale_S * bg.S_YM
    S_kin_phys = scale_S * bg.S_kin
    S_pot_phys = scale_S * bg.S_pot
    S_LO_exact = scale_S * bg.S_tot
    S_LO_29 = (29.0 / np.sqrt(2.0)) * phi0

    # Cubic gauge-loop piece inside S_LO^rad:
    #   V_cubic(rho) = -(g_eff^2 / (2*pi)) * rho^{3/2}
    #   => S_cubic = (1/g_eff^2) * int d^3r [-g_eff^2/(2*pi) * (H^3 - 1)] = -2 * int dr r^2 (H^3 - 1) > 0
    rb = bg.r_grid[1:]
    Hb = bg.H[1:]
    S_cubic = -2.0 * float(simpson(rb * rb * (Hb**3 - 1.0), x=rb))

    # Zero-mode prefactors
    zm = compute_zero_modes(bg)
    # In units of g_3^6 (m_W / g_3^2 = v_3 / sqrt(2) = phi0 / 2):
    ln_mw_over_g32_6 = 6.0 * np.log(0.5 * phi0)
    ln_Z_zero_g3 = ln_mw_over_g32_6 + zm["ln_zero_prod"]

    # Negative & zero mode spectral check (optional / key benchmarks)
    spec = check_zero_and_negative_modes(bg) if check_spectrum else None

    # Full 3D EFT fluctuation determinant (NO A_0 -> fp_weight = -2.0)
    det = compute_det(
        bg,
        fp_weight=-2.0,
        K_base=K_base,
        K_slope=K_slope,
        nu_max=nu_max,
        n_nu=n_nu,
        w_minus=(spec["w_minus"] if spec is not None else None),
    )

    # Homogeneous 1-loop 3D effective potential integral (-int d^3r [V_1l(H) - V_1l(1)])
    hom = homogeneous_1loop_3d_integral(bg)

    # Scheme A (strict add-and-subtract cubic resummation, NO double counting):
    #   ln_kappa_sub_A = ln_kappa_full_MW + S_cubic
    #                  = ln_k_tilde_MW + (tad_rest + S_cubic)
    ln_k_sub_A = det["ln_k_full_MW"] + S_cubic
    # Scheme B (diagnostic only: subtracts Re[V_1l^hom] without adding V_1l^hom - V_cubic back
    # into S_LO_exact; hence B - A = +1.53..+2.45 is a derivative-expansion diagnostic, not strict NLO):
    ln_k_sub_B = det["ln_k_full_MW"] - hom["lnk_1loop_total_re"]
    # Also note: relative to -S_LO_29 (2506.04939's approximation), we track (S_LO_29 - S_LO_exact)!
    delta_S_29 = S_LO_29 - S_LO_exact  # add to -S_LO_exact to rewrite in terms of -S_LO_29

    # Dimensionless statistical factor ln(Z_stat / (V g_3^6)):
    ln_stat_A = -S_LO_exact + ln_Z_zero_g3 + ln_k_sub_A
    ln_stat_B = -S_LO_exact + ln_Z_zero_g3 + ln_k_sub_B
    # Effective offset relative to 2506.04939's -(29/sqrt(2))*phi0 curve:
    offset_stat_A_vs_29 = ln_stat_A - (-S_LO_29)
    offset_stat_B_vs_29 = ln_stat_B - (-S_LO_29)
    offset_stat_tilde_vs_29 = (-S_LO_exact + ln_Z_zero_g3 + det["ln_k_tilde_MW"]) - (-S_LO_29)

    # Parameter-free overdamped Langer-Kramers dynamical factor for Gamma_diff / (g_3^{10}/sigma_el):
    #   Gamma_diff = 2 * (omega_-^2 / (2*pi*sigma_el)) * (Z_stat / V)
    #   omega_-^2 = w_-^2 * m_W^2 = w_-^2 * (phi0/2)^2 * g_3^4
    #   => ln_dyn_Langer = ln( (w_-^2 * phi0^2) / (4*pi) )
    w_m = det["w_minus"]
    ln_dyn_Langer = float(np.log((w_m * w_m * phi0 * phi0) / (4.0 * np.pi)))
    # Also naive TST factor ln(w_- * phi0 / (4*pi)) (for reference only; not overdamped EFT)
    ln_dyn_TST = float(np.log(2.0 * (w_m * phi0 / 2.0) / (2.0 * np.pi)))
    ln_Gamma_full_A = ln_stat_A + ln_dyn_Langer
    ln_Gamma_full_B = ln_stat_B + ln_dyn_Langer
    ln_Gamma_LO_no_pot_A = offset_stat_A_vs_29 + ln_dyn_Langer - S_LO_29

    # Note: also convert ln_k_sub_A to g*v units for comparison to hep-th/9402078 Table 1
    ln_k_tilde_gv = det["ln_k_tilde_gv"]
    ln_k_sub_A_gv = ln_k_sub_A - 6.0 * np.log(2.0)

    # Lattice comparison (if x in LATTICE_FITS)
    lat_info = None
    if x in LATTICE_FITS:
        sl, sle, ic, ice, sh = LATTICE_FITS[x]
        ln_G_lat = sl * y + ic
        ln_G_lat_err = float(np.hypot(sle * y, ice))
        lat_info = {
            "ln_Gamma_lat_fit": ln_G_lat,
            "ln_Gamma_lat_err": ln_G_lat_err,
            "stat_shift_2506_04939": sh,
            "diff_full_A_minus_lat": ln_Gamma_full_A - ln_G_lat,
            "diff_full_B_minus_lat": ln_Gamma_full_B - ln_G_lat,
            "diff_stat_A_minus_shift": (offset_stat_A_vs_29 - sh) if sh is not None else None,
            "diff_stat_B_minus_shift": (offset_stat_B_vs_29 - sh) if sh is not None else None,
        }

    # Check tachyonic barrier curvature (for V_LO^rad, min of d2V_LO/dphi^2):
    #   V_LO(phi) = 0.5 y phi^2 - (1/(16 pi)) phi^3 + 0.25 x phi^4
    #   m_H^2(phi) = y - (3/(8 pi)) phi + 3 x phi^2; min at phi = 1/(16 pi x)
    phi_min_m2 = 1.0 / (16.0 * np.pi * x)
    m2_min_in_mw = (y - 3.0 / (256.0 * np.pi * np.pi * x)) / ((0.5 * phi0) ** 2)

    rec = {
        "x": x,
        "y": y,
        "mode": mode,
        "v3": v3,
        "phi0": phi0,
        "m_H_over_m_W": m_H,
        "R_max": R_max,
        "virial_err": bg.virial_err,
        "max_bvp_res": bg.max_bvp_res,
        "S_YM": S_YM_phys,
        "S_kin": S_kin_phys,
        "S_pot": S_pot_phys,
        "S_LO_exact": S_LO_exact,
        "S_LO_29": S_LO_29,
        "delta_S_29": delta_S_29,
        "S_cubic": S_cubic,
        "w_minus": w_m,
        "ln_zero_prod_hat": zm["ln_zero_prod"],
        "ln_mw_over_g32_6": ln_mw_over_g32_6,
        "ln_Z_zero_g3": ln_Z_zero_g3,
        "ln_k_tilde_MW": det["ln_k_tilde_MW"],
        "ln_k_tilde_gv": ln_k_tilde_gv,
        "tad_rest_3d": det["tad_rest"],
        "ln_k_full_MW": det["ln_k_full_MW"],
        "ln_k_sub_A_MW": ln_k_sub_A,
        "ln_k_sub_A_gv": ln_k_sub_A_gv,
        "ln_k_sub_B_MW": ln_k_sub_B,
        "tad_plus_Scubic": det["tad_rest"] + S_cubic,
        "phi3_3d": det["phi3_est"],
        "C3": det["C3"],
        "I_hi_Fren": det["I_hi_Fren"],
        "max_abs_K_tail": det["max_abs_K_tail"],
        "hom_1loop": hom,
        "m2_min_LO_over_mW2": float(m2_min_in_mw),
        "ln_stat_A": ln_stat_A,
        "ln_stat_B": ln_stat_B,
        "offset_stat_A_vs_29": offset_stat_A_vs_29,
        "offset_stat_B_vs_29": offset_stat_B_vs_29,
        "offset_stat_tilde_vs_29": offset_stat_tilde_vs_29,
        "ln_dyn_Langer": ln_dyn_Langer,
        "ln_dyn_TST": ln_dyn_TST,
        "ln_Gamma_full_A": ln_Gamma_full_A,
        "ln_Gamma_full_B": ln_Gamma_full_B,
        "lattice": lat_info,
        "spectral_check": (
            {k: v for k, v in spec.items() if not k.endswith("_vals")} if spec is not None else None
        ),
    }
    return bg, rec


def main():
    t0 = time.time()
    out = {"benchmarks": [], "convergence_rad": [], "yf_curve": []}

    # 1. Strict convergence table at the core radiative benchmark (x=0.022, y=0.022)
    print("=== [1] Convergence check at radiative benchmark (x=0.022, y=0.022) ===")
    conv_cfgs = [
        ("K_base=25, nm=6.5, n=18, R=auto", dict(K_base=25, K_slope=7.0, nu_max=6.5, n_nu=18, R_max_override=None)),
        ("K_base=40, nm=6.5, n=20, R=auto", dict(K_base=40, K_slope=9.0, nu_max=6.5, n_nu=20, R_max_override=None)),
        ("K_base=55, nm=6.5, n=20, R=auto", dict(K_base=55, K_slope=11.0, nu_max=6.5, n_nu=20, R_max_override=None)),
        ("K_base=40, nm=9.0, n=22, R=auto", dict(K_base=40, K_slope=9.0, nu_max=9.0, n_nu=22, R_max_override=None)),
        ("K_base=40, nm=13.0, n=26, R=auto", dict(K_base=40, K_slope=9.0, nu_max=13.0, n_nu=26, R_max_override=None)),
        ("K_base=40, nm=6.5, n=28, R=auto", dict(K_base=40, K_slope=9.0, nu_max=6.5, n_nu=28, R_max_override=None)),
        ("K_base=40, nm=6.5, n=20, R=80",   dict(K_base=40, K_slope=9.0, nu_max=6.5, n_nu=20, R_max_override=80.0)),
    ]
    for label, kw in conv_cfgs:
        _, rec = solve_one_point(0.022, 0.022, mode="rad", **kw)
        print(
            f"  {label}: mH/mW={rec['m_H_over_m_W']:.4f} R={rec['R_max']:.1f} "
            f"ln_k~_gv={rec['ln_k_tilde_gv']:+.4f} ln_k_subA_gv={rec['ln_k_sub_A_gv']:+.4f} "
            f"offA={rec['offset_stat_A_vs_29']:+.3f} lnG_A={rec['ln_Gamma_full_A']:+.3f} tail={rec['max_abs_K_tail']:.4f}"
        )
        out["convergence_rad"].append({"label": label, "ln_k_tilde_gv": rec["ln_k_tilde_gv"], "ln_k_sub_A_gv": rec["ln_k_sub_A_gv"], "offset_stat_A_vs_29": rec["offset_stat_A_vs_29"], "ln_Gamma_full_A": rec["ln_Gamma_full_A"], "C3": rec["C3"], "I_hi": rec["I_hi_Fren"], "max_tail": rec["max_abs_K_tail"], "R_max": rec["R_max"]})

    # 2. Full benchmark scan across x and y
    # Note: for x=0.05, y=-0.01 has tiny barrier; check m_H/m_W > 0!
    points = [
        # x = 0.0152473 (2205.07238 strong FOPT benchmark)
        (0.0152473, 0.032, "rad", False),
        (0.0152473, 0.042, "rad", True),
        (0.0152473, 0.050, "rad", False),
        # x = 0.022 (2506.04939 fixed_x_rate_0.022.pdf, shift +7.5!)
        (0.022, 0.016, "rad", False),
        (0.022, 0.020, "rad", False),
        (0.022, 0.022, "rad", True),
        (0.022, 0.028, "rad", False),
        (0.022, 0.030, "rad", False),
        # x = 0.025 (washout boundary, 2508.09989 eq:fitSph!)
        (0.025, 0.010, "rad", False),
        (0.025, 0.018, "rad", False),
        (0.025, 0.022, "rad", True),
        (0.025, 0.025, "rad", False),
        # x = 0.035 (bridge)
        (0.035, -0.020, "rad", False),
        (0.035,  0.000, "rad", True),
        (0.035,  0.010, "rad", False),
        # x = 0.050 (2506.04939 fixed_x_rate_0.05.pdf, shift +10!)
        (0.050, -0.090, "rad", False),
        (0.050, -0.050, "rad", True),
        (0.050, -0.020, "rad", False),
        (0.050, -0.010, "rad", False),
        (0.050, -0.050, "tree", False),
        # x = 0.080 (near endpoint x_* = 0.0983)
        (0.080, -0.150, "rad", False),
        (0.080, -0.100, "rad", False),
        (0.080, -0.050, "rad", False),
        (0.080, -0.100, "tree", False),
        # x = 0.150 (2506.04939 fixed_x_rate_0.15.pdf, shift +8.5!)
        (0.150, -0.450, "rad", False),
        (0.150, -0.300, "rad", True),
        (0.150, -0.200, "rad", False),
        (0.150, -0.300, "tree", True),
        # x = 0.290 (SM crossover bridge)
        (0.290, -0.300, "tree", False),
        (0.290, -0.500, "tree", False),
    ]

    print("\n=== [2] Full 3D SU(2)-Higgs EFT radiative + crossover scan ===")
    hdr = (
        f"{'x':>8s} {'y':>7s} {'m':>4s} | {'phi0':>5s} {'mH/W':>5s} {'w-':>5s} | "
        f"{'S_LO':>6s} {'dS29':>5s} {'Scub':>6s} | {'lnZm':>6s} {'k~gv':>6s} {'tad+Sc':>6s} {'kAgv':>6s} | "
        f"{'offA':>6s} {'offB':>6s} {'lDyn':>5s} | {'lnGA':>7s} {'lnGlat':>7s} {'diff':>6s}"
    )
    print(hdr)
    for x, y, mode, chk in points:
        _, rec = solve_one_point(
            x, y, mode=mode, K_base=40, K_slope=9.0, nu_max=6.5, n_nu=20, check_spectrum=chk
        )
        out["benchmarks"].append(rec)
        lat_s = f"{rec['lattice']['ln_Gamma_lat_fit']:+7.2f}" if rec["lattice"] else "    n/a"
        dif_s = f"{rec['lattice']['diff_full_A_minus_lat']:+6.2f}" if rec["lattice"] else "   n/a"
        print(
            f"{x:8.5f} {y:+7.3f} {mode:>4s} | {rec['phi0']:5.3f} {rec['m_H_over_m_W']:5.3f} {rec['w_minus']:5.3f} | "
            f"{rec['S_LO_exact']:6.2f} {rec['delta_S_29']:+5.2f} {rec['S_cubic']:6.2f} | "
            f"{rec['ln_Z_zero_g3']:+6.2f} {rec['ln_k_tilde_gv']:+6.2f} {rec['tad_plus_Scubic']:+6.2f} {rec['ln_k_sub_A_gv']:+6.2f} | "
            f"{rec['offset_stat_A_vs_29']:+6.2f} {rec['offset_stat_B_vs_29']:+6.2f} {rec['ln_dyn_Langer']:+5.2f} | "
            f"{rec['ln_Gamma_full_A']:+7.2f} {lat_s} {dif_s}"
        )
        if chk and rec["spectral_check"] is not None:
            sc = rec["spectral_check"]
            print(f"    [SPECTRAL CHECK] M0_sign={sc['M0_sign']} M0_flips={sc['M0_flips']} E0/FP0/FP1/M2_flips={sc['E0_flips']}/{sc['FP0_flips']}/{sc['FP1_flips']}/{sc['M2_flips']} M1_drift={sc['M1_zm_drift']:.2e} E1_drift={sc['E1_zm_drift']:.2e}")
            print(f"    [1-LOOP HOM] gauge={rec['hom_1loop']['lnk_1loop_gauge']:+.2f} gold={rec['hom_1loop']['lnk_1loop_gold_re']:+.2f} higgs_re={rec['hom_1loop']['lnk_1loop_higgs_re']:+.2f} higgs_im={rec['hom_1loop']['lnk_1loop_higgs_im']:+.3f} min_mH2={rec['hom_1loop']['min_mH2']:+.3f}")
        Path("submission/PC-011328/radiative_results.json").write_text(json.dumps(out, indent=2))

    # 3. Compute freeze-out curve y_f(x) under LO, NLO (Scheme A), NLO (Scheme B), and lattice!
    # Freeze-out condition (2506.04939 eq. rate_freeze_cond):
    #   ln Gamma_tilde(x, y_f) + ln((g_3^2)^5 / (sigma_el T^4)) = -38.3 +/- 0.5
    # With SM g_3^2 = 0.4 T, sigma_el = 0.91895 T: ln(0.4^5 / 0.91895) = -4.497,
    # so target ln Gamma_tilde_f = -33.80 +/- 0.50 (matches 2508.09989 eq:fitSph at x=0.025, y_f=0.0223 -> -33.7!).
    target_lnG = -33.80
    print(f"\n=== [3] Freeze-out curve y_f(x) at ln Gamma_tilde = {target_lnG:.2f} (SM g_3^2=0.4T, sigma_el=0.919T) ===")
    for x in [0.018, 0.020, 0.022, 0.025, 0.028, 0.030, 0.033, 0.040, 0.050]:
        def f_lo(yv):
            v3 = radiative_v3(x, yv)
            return -(29.0 / np.sqrt(2.0)) * np.sqrt(2.0) * v3 - target_lnG
        y_c_lo = 1.0 / (128.0 * np.pi**2 * x)
        y_sp_lo = 9.0 / (1024.0 * np.pi**2 * x)
        if f_lo(y_sp_lo - 1e-4) > 0:
            y_lo_val = float(brentq(f_lo, -0.15, y_sp_lo - 1e-4))
            center_y = y_lo_val
        else:
            y_lo_val = None
            center_y = y_sp_lo - 0.015
        # Sample 5 bracket points once and interpolate cleanly (fast & smooth!)
        lo_b = max(-0.18, center_y - 0.032)
        hi_b = min(y_sp_lo - 0.002, center_y + 0.025)
        if x <= 0.025:
            lo_b = max(lo_b, 0.004)
        ys = np.linspace(lo_b, hi_b, 5)
        vals_ex, vals_A, vals_B = [], [], []
        try:
            for yv in ys:
                _, r = solve_one_point(x, float(yv), mode="rad", K_base=35, K_slope=8.0, nu_max=6.5, n_nu=18)
                vals_ex.append(-r["S_LO_exact"] - target_lnG)
                vals_A.append(r["ln_Gamma_full_A"] - target_lnG)
                vals_B.append(r["ln_Gamma_full_B"] - target_lnG)
            from scipy.interpolate import CubicSpline
            def find_root_cs(yv_arr, fv_arr):
                cs = CubicSpline(yv_arr, fv_arr)
                # Find sign change or nearest linear extrapolation
                for k in range(len(yv_arr) - 1):
                    if fv_arr[k] * fv_arr[k + 1] <= 0:
                        return float(brentq(cs, yv_arr[k], yv_arr[k + 1]))
                # Linear fit fallback if slightly outside bracket
                sl, ic = np.polyfit(yv_arr, fv_arr, 1)
                return float(-ic / sl)
            y_lo_ex = find_root_cs(ys, vals_ex) if (min(vals_ex) <= 0 <= max(vals_ex)) else None
            y_A = find_root_cs(ys, vals_A)
            y_B = find_root_cs(ys, vals_B)
            # Propagate +/- 0.5 uncertainty in cosmology condition
            y_A_p = find_root_cs(ys, np.array(vals_A) - 0.5)
            y_A_m = find_root_cs(ys, np.array(vals_A) + 0.5)
            y_lat = yf_lattice(x) if x <= 0.035 else None
            s_lo29 = f"{y_lo_val:+.4f}" if y_lo_val is not None else "  none "
            s_loex = f"{y_lo_ex:+.4f}" if y_lo_ex is not None else "  none "
            print(
                f"  x={x:.3f}: y_cLO={y_c_lo:+.4f}, y_f(LO29)={s_lo29}, y_f(LOex)={s_loex}, "
                f"y_f(NLO_A)={y_A:+.4f} [{y_A_m:+.4f},{y_A_p:+.4f}], y_f(NLO_B)={y_B:+.4f}, "
                f"y_f(lat)={f'{y_lat:+.4f}' if y_lat is not None else '  n/a '}"
            )
            out["yf_curve"].append({
                "x": x, "y_c_LO": float(y_c_lo),
                "yf_LO_29": (float(y_lo_val) if y_lo_val is not None else None),
                "yf_LO_exact": (float(y_lo_ex) if y_lo_ex is not None else None),
                "yf_NLO_A": float(y_A),
                "yf_NLO_A_lo": float(y_A_m), "yf_NLO_A_hi": float(y_A_p),
                "yf_NLO_B": float(y_B), "yf_lat_fit": (float(y_lat) if y_lat is not None else None),
            })
        except Exception as exc:
            print(f"  x={x:.3f}: y_f(LO_29)={y_lo_val}, NLO scan failed ({exc})")

    out_path = Path("submission/PC-011328/radiative_results.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
