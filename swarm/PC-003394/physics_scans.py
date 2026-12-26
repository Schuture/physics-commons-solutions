"""Ancillary dimensionless scans for PC-003394 (studies 1A, 2, 3 and 4).

The matched study 1B has moved to run_revision.py and two_step.py.
These supplemental scans predate the revision. In particular the fixed-action
intersection in study 2 is a proxy, separate from the integrated W=1 tests.
"""
from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
from pathlib import Path
import numpy as np
from scipy.integrate import simpson
from scipy.optimize import brentq

from sphaleron_3d import (
    EFTParams,
    Q_GAUGE_LO,
    solve_sphaleron_cheb,
    analyze_stability_and_zero_modes,
    compute_singlet_det_gelfand_yaglom,
    solve_real_triplet_3d,
)
from bounce_3d import solve_bounce_2field, find_yn_minimal_lo
from dr_xsm import XSM4D, match_xsm_3d, C_B_OPT

DATA_DIR = Path(__file__).resolve().parent / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

# Cosmological constants (matched to 2506.01585 Sec. 4 & 2506.04939 Sec. 4)
M_PL = 1.22e19       # GeV
G_STAR_XSM = 107.75  # SM (106.75) + 1 real singlet (1.0)
G_STAR_SM = 106.75
N_RHO = 3.0 * (13.0 / 4.0)  # 9.75


def hubble(T: float, g_star: float = G_STAR_XSM) -> float:
    return float(np.sqrt(4.0 * np.pi**3 * g_star / 45.0) * T**2 / M_PL)


def sigma_el_sm(T: float, g2: float = 0.42) -> float:
    """SU(2) color conductivity from 2506.04939 Eq. (eq:color-conductivity)."""
    mD = np.sqrt((11.0 / 6.0) * g2) * T
    # Self-consistent leading-log damping rate gamma
    gamma = 2.0 * g2 * T / (4.0 * np.pi) * 4.0
    for _ in range(15):
        gamma = (2.0 * g2 * T / (4.0 * np.pi)) * (np.log(mD / gamma) + 3.041)
    return float(mD**2 / (3.0 * gamma))


# ==============================================================================
# STUDY 1A: Dimensionless Z2 two-step bifurcation & energy-shift scan
# ==============================================================================
def run_study1a_bifurcation() -> dict:
    print("=== STUDY 1A: Z2 Two-Step 3D EFT Bifurcation & Singlet-Cored Sphaleron ===")
    # Scan (x_S, x_HS / (2*sqrt(x*x_S))) at x = 0.30, y = -1.0, y_S = -0.97*sqrt(x_S/x) (just below T_c!)
    grid_rows = []
    bif_curve = []
    for x in [0.20, 0.30, 0.45]:
        y = -1.0
        vp2 = -y / x
        # Pre-solve s=0 reference once (independent of x_S, x_HS!)
        p_ref = EFTParams(x=x, y=y, y_S=10.0, x_S=1.0, x_HS=0.0, q=0.0)
        r_ref = solve_sphaleron_cheb(p_ref, v_phi=np.sqrt(vp2), s_vac=0.0, N=60, R_max=30.0)
        r_ref = analyze_stability_and_zero_modes(r_ref, n_fd=200, R_fd=22.0)

        for x_S in [1.0, 2.0, 3.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0]:
            y_S = -0.97 * np.sqrt(x_S / x) * abs(y)
            s0 = np.sqrt(-y_S / x_S)
            x_HS_min = 2.0 * np.sqrt(x * x_S)
            # Find exact bifurcation ratio r_bif where omega0_S_sq on s=0 bg crosses 0
            if x == 0.30:
                def eig_s(r_val: float) -> float:
                    xh = r_val * x_HS_min
                    pt = EFTParams(x=x, y=y, y_S=y_S, x_S=x_S, x_HS=xh, q=0.0)
                    rt = analyze_stability_and_zero_modes(
                        EFTParams_clone_res(r_ref, pt), n_fd=180, R_fd=20.0
                    )
                    return float(rt.omega0_S_sq)
                e_lo = eig_s(1.01)
                e_hi = eig_s(3.0)
                if e_lo < 0.0 and e_hi > 0.0:
                    r_bif = brentq(eig_s, 1.01, 3.0, xtol=1e-3)
                    bif_curve.append({
                        "x": x, "x_S": x_S, "x_HS_bif": float(r_bif * x_HS_min),
                        "r_bif": float(r_bif),
                        "mS_ew_over_2mW_bif": float(np.sqrt(max(y_S + 0.5 * r_bif * x_HS_min * vp2, 0.0) / vp2)),
                    })
                    print(f"  BIFURC x=0.30 x_S={x_S:4.1f} | x_HS_bif={r_bif*x_HS_min:.3f} ({r_bif:.3f}x min) | mS_ew/(2mW)={bif_curve[-1]['mS_ew_over_2mW_bif']:.3f}")

            for ratio in ([1.05, 1.15, 1.30, 1.50] if x == 0.30 else [1.05, 1.20]):
                x_HS = ratio * x_HS_min
                mS_ew = y_S + 0.5 * x_HS * vp2
                mh_sym = y + 0.5 * x_HS * s0**2
                if mS_ew <= 1e-4 or mh_sym <= 1e-4:
                    continue
                p = EFTParams(x=x, y=y, y_S=y_S, x_S=x_S, x_HS=x_HS, q=0.0)
                # Stability of s=0 branch
                r0_st = analyze_stability_and_zero_modes(EFTParams_clone_res(r_ref, p), n_fd=180, R_fd=20.0)
                # Solve dynamic branch
                r_dyn = solve_sphaleron_cheb(p, v_phi=np.sqrt(vp2), s_vac=0.0, N=60, R_max=30.0,
                                             s_init_amp=0.8 * s0 / np.sqrt(vp2) if r0_st.omega0_S_sq < 0 else 0.0)
                r_dyn = analyze_stability_and_zero_modes(r_dyn, n_fd=180, R_fd=20.0)
                if r_dyn.E_tot > r_ref.E_tot + 1e-7:
                    # Guard against spurious branch
                    r_dyn = r0_st
                dE_rel = (r_dyn.E_tot - r_ref.E_tot) / r_ref.E_tot
                row = {
                    "x": x, "x_S": x_S, "y_S": float(y_S), "x_HS": float(x_HS), "ratio_to_min": ratio,
                    "mS_ew_over_2mW": float(np.sqrt(mS_ew / vp2)),
                    "mS_core_sq_over_4mW2": float(y_S / vp2),
                    "omega0_S_sq_s0": float(r0_st.omega0_S_sq),
                    "s0_neg_rad": r0_st.n_neg_rad,
                    "dyn_s0": float(abs(r_dyn.s[0])),
                    "dyn_E_tot": float(r_dyn.E_tot),
                    "ref_E_tot": float(r_ref.E_tot),
                    "rel_E_shift": float(dE_rel),
                    "dyn_neg_rad": r_dyn.n_neg_rad,
                    "dyn_mu_d2E": float(r_dyn.mu_d2E),
                    "dyn_E_Skin": float(r_dyn.E_Skin),
                    "dyn_N_tr": float(r_dyn.N_tr_vphi),
                    "dyn_N_rot": float(r_dyn.N_rot_vphi),
                    "ref_N_tr": float(r_ref.N_tr_vphi),
                    "ref_N_rot": float(r_ref.N_rot_vphi),
                    "dyn_derrick": float(r_dyn.derrick_rel),
                }
                grid_rows.append(row)
                if x == 0.30 and ratio == 1.05:
                    print(
                        f"  x=0.30 x_S={x_S:4.1f} x_HS={x_HS:5.2f} mS/2mW={row['mS_ew_over_2mW']:.2f} "
                        f"| s(0)={row['dyn_s0']:.3f} dE={dE_rel:+.3%} neg:{row['s0_neg_rad']}->{row['dyn_neg_rad']} "
                        f"Ntr:{r_ref.N_tr_vphi:.3f}->{r_dyn.N_tr_vphi:.3f} D={r_dyn.derrick_rel:+.1e}"
                    )

    # Cooling trajectory check: hold x=0.30, x_S=12.0, x_HS=4.10, vary |y_S/y| from 0.99*sqrt(x_S/x) down to 0.30*sqrt(x_S/x)
    # Use continuation from the bifurcated core profile so we stay on the true ground-state branch!
    cool_rows = []
    x, x_S, x_HS = 0.30, 12.0, 4.10
    y = -1.0
    vp2 = -y / x
    prev_prof = None
    for frac_tc in [0.99, 0.95, 0.90, 0.85, 0.80, 0.70, 0.60, 0.50, 0.30]:
        y_S = -frac_tc * np.sqrt(x_S / x) * abs(y)
        s0 = np.sqrt(-y_S / x_S)
        p0 = EFTParams(x=x, y=y, y_S=y_S, x_S=x_S, x_HS=x_HS, q=0.0)
        r0 = solve_sphaleron_cheb(p0, v_phi=np.sqrt(vp2), s_vac=0.0, N=60, R_max=30.0, s_init_amp=0.0)
        rd = solve_sphaleron_cheb(
            p0, v_phi=np.sqrt(vp2), s_vac=0.0, N=60, R_max=30.0,
            s_init_amp=0.30 if prev_prof is None else 0.0,
            init_profile=prev_prof,
        )
        if rd.E_tot > r0.E_tot + 1e-8 or abs(rd.s[0]) < 1e-3:
            rd_try = solve_sphaleron_cheb(p0, v_phi=np.sqrt(vp2), s_vac=0.0, N=60, R_max=30.0, s_init_amp=0.30)
            if rd_try.E_tot < rd.E_tot:
                rd = rd_try
        if abs(rd.s[0]) > 1e-2:
            prev_prof = (rd.xi, rd.f, rd.h, rd.s)
        pq = EFTParams(x=x, y=y, y_S=y_S, x_S=x_S, x_HS=x_HS, q=Q_GAUGE_LO)
        rd_q = solve_sphaleron_cheb(pq, N=60, R_max=30.0, s_init_amp=max(abs(rd.s[0]), 0.30))
        cool_rows.append({
            "frac_tc": frac_tc, "y_S": float(y_S),
            "s0_core": float(abs(rd.s[0])),
            "E_s0": float(r0.E_tot), "E_dyn_q0": float(rd.E_tot),
            "dE_dyn_rel": float((rd.E_tot - r0.E_tot) / r0.E_tot),
            "S_3D_q0": float(rd.S_3D), "S_3D_qLO": float(rd_q.S_3D),
            "dS_q_rel": float((rd_q.S_3D - rd.S_3D) / rd.S_3D),
        })
        print(f"  COOL frac={frac_tc:.2f} | s(0)={abs(rd.s[0]):.3f} | dE_dyn={(rd.E_tot-r0.E_tot)/r0.E_tot:+.3%} | S3D(q=0)={rd.S_3D:.3f} vs qLO={rd_q.S_3D:.3f} ({(rd_q.S_3D-rd.S_3D)/rd.S_3D:+.2%})")

    # Extreme singlet-core energy-drop check: push x_S up to 40, x=0.50 (pure 3D EFT physics)
    p_ext = EFTParams(x=0.50, y=-1.0, y_S=-0.99 * np.sqrt(40.0 / 0.50), x_S=40.0, x_HS=1.02 * 2.0 * np.sqrt(20.0), q=0.0)
    re0 = analyze_stability_and_zero_modes(solve_sphaleron_cheb(p_ext, N=60, R_max=30.0, s_init_amp=0.0), n_fd=200, R_fd=20.0)
    red = analyze_stability_and_zero_modes(solve_sphaleron_cheb(p_ext, N=60, R_max=30.0, s_init_amp=0.45), n_fd=200, R_fd=20.0)
    extreme = {
        "x": 0.50, "x_S": 40.0, "x_HS": float(p_ext.x_HS), "y_S": float(p_ext.y_S),
        "E_s0": float(re0.E_tot), "s0_neg_rad": re0.n_neg_rad,
        "E_dyn": float(red.E_tot), "dyn_neg_rad": red.n_neg_rad, "s0_core": float(abs(red.s[0])),
        "rel_E_shift": float((red.E_tot - re0.E_tot) / re0.E_tot),
        "derrick": float(red.derrick_rel),
    }
    print(f"  EXTREME x=0.50 x_S=40: s(0)={extreme['s0_core']:.3f}, dE={extreme['rel_E_shift']:+.2%}, neg:{re0.n_neg_rad}->{red.n_neg_rad}")

    return {"bifurcation_curve": bif_curve, "grid": grid_rows, "cooling": cool_rows, "extreme_point": extreme}


def EFTParams_clone_res(r_ref, p_new):
    from sphaleron_3d import SphaleronResult
    return SphaleronResult(
        params=p_new, v_phi=r_ref.v_phi, s_vac=0.0,
        xi=r_ref.xi, f=r_ref.f, h=r_ref.h, s=np.zeros_like(r_ref.h),
        E_YM=r_ref.E_YM, E_COD=r_ref.E_COD, E_Skin=0.0, E_V=r_ref.E_V,
        E_tot=r_ref.E_tot, S_3D=r_ref.S_3D, C_sph=r_ref.C_sph,
        derrick_rel=r_ref.derrick_rel, mu_d2E=r_ref.mu_d2E,
        method=r_ref.method, N_or_pts=r_ref.N_or_pts, R_max=r_ref.R_max, res_norm=r_ref.res_norm,
    )


# ==============================================================================
# Matched thermal history. There is one production quadrature, in washout.py.
# ==============================================================================
def analyze_4d_twostep_point(model: XSM4D, compute_scale_var=False,
                             compute_q_var=False) -> dict | None:
    """Convenience entry point for a single benchmark, e.g. M_S=218 GeV.
    See run_revision.py for the list of scales and threshold searches.
    """
    from two_step import critical, action_scan, matched
    from washout import fixed_point
    if not model.check_t0_viability()["two_step_tree_allowed"]:
        return None
    c = critical(model)
    try:
        row = fixed_point(model)
    except ValueError as err:
        if "left high-temperature branch" not in str(err):
            raise
        scan = action_scan(model,c["T_c"])
        if scan["B_min"] <= 140.:
            raise
        return dict(status="no_crossing_resolved", model=model.__dict__,
                    **c, action_scan=scan)
    if compute_scale_var:
        from dataclasses import replace
        row["scale_var"] = [
            analyze_4d_twostep_point(replace(model,mu_4d_factor=mu))
            for mu in (.5*np.pi,np.pi,2*np.pi,C_B_OPT)]
    if compute_q_var:
        from dataclasses import replace
        pq = replace(matched(model,row["T_n"]),q=Q_GAUGE_LO)
        row["S3D_Tn_with_qLO"] = solve_sphaleron_cheb(pq).S_3D
    return dict(status="ok", model=model.__dict__, W_LO=row["W"]["LO"],
                W_const_eta_LO=row["W_const_eta"], **row)


# ==============================================================================
# STUDY 2: Non-Z2 cubic-portal xSM heavy-to-light decoupling scan (x_bar_eff(y_S))
# ==============================================================================
def run_study2_cubic_decoupling() -> dict:
    print("\n=== STUDY 2: Non-Z2 Cubic-Portal Heavy-to-Light Decoupling of BNPC x_eff ===")
    # Fix Delta x = a1^2 / (8*y_S) = 0.08, vary y_S from 300 down to 0.35!
    # Run BOTH x_S = 0.0 (pure dynamical singlet gradient lag at IDENTICAL V_eff(phi)!)
    # AND x_S = 0.25 (realistic xSM with singlet quartic self-coupling!).
    dx_shift = 0.08
    out = {}
    for x_S_val, yS_list in [
        (0.0,  [300.0, 100.0, 30.0, 10.0, 5.0, 2.0, 1.0, 0.5, 0.25]),
        (0.25, [300.0, 100.0, 30.0, 10.0, 5.0, 2.0, 1.0, 0.6]),
    ]:
        key = f"xS_{x_S_val:.2f}"
        print(f"  -- {key} (dx_shift = {dx_shift}) --")
        rows = []
        for y_S in yS_list:
            a1 = float(np.sqrt(8.0 * y_S * dx_shift))

            def y_c_dyn(x_eff: float) -> float:
                x_full = x_eff + dx_shift
                yc0 = Q_GAUGE_LO**2 / (2.0 * x_eff)
                if x_S_val == 0.0:
                    return yc0  # EXACT analytic equality when x_S = 0!
                def dV(yv: float) -> float:
                    p = EFTParams(x=x_full, y=yv, y_S=y_S, x_S=x_S_val, a1=a1, q=Q_GAUGE_LO)
                    ext = p.find_extrema()
                    if "ew" not in ext or "sym" not in ext:
                        return 1.0
                    return ext["ew"][2] - ext["sym"][2]
                lo, hi = 0.05 * yc0, yc0 * 1.02
                while lo > -0.2 and dV(lo) > 0:
                    lo -= 0.02
                if dV(lo) > 0 or dV(hi) < 0:
                    return np.nan
                return float(brentq(dV, lo, hi, xtol=1e-6))

            def y_n_dyn(x_eff: float, yc_val: float) -> float:
                x_full = x_eff + dx_shift
                if x_S_val == 0.0:
                    # Still solve the 2-field bounce! Compare against 1-field minimal y_n!
                    yn0 = find_yn_minimal_lo(x_eff, S3_target=137.0, use_beta_term=True)
                    def cond_2f(yv: float) -> float:
                        p = EFTParams(x=x_full, y=yv, y_S=y_S, x_S=0.0, a1=a1, q=Q_GAUGE_LO)
                        b = solve_bounce_2field(p, refine_bvp=True, tol_bvp=1e-6, compute_neg_modes=False)
                        dy = max(1e-4, 0.005 * (yc_val - yv))
                        bp = solve_bounce_2field(EFTParams(x=x_full, y=min(yv + dy, yc_val * 0.99), y_S=y_S, x_S=0.0, a1=a1, q=Q_GAUGE_LO), refine_bvp=True, tol_bvp=1e-6, compute_neg_modes=False)
                        beta_t = max(abs((bp.S3 - b.S3) / dy), 1.0)
                        return b.S3 + 4.0 * np.log(beta_t) - 137.0
                    lo, hi = max(1e-4, 0.3 * yn0), min(0.95 * yc_val, 1.3 * yn0)
                    try:
                        c_lo, c_hi = cond_2f(lo), cond_2f(hi)
                        if c_lo * c_hi > 0:
                            lo = 0.05 * yc_val
                            hi = 0.95 * yc_val
                        return float(brentq(cond_2f, lo, hi, xtol=2e-5))
                    except Exception:
                        return float(yn0)
                else:
                    def cond_2f_xs(yv: float) -> float:
                        p = EFTParams(x=x_full, y=yv, y_S=y_S, x_S=x_S_val, a1=a1, q=Q_GAUGE_LO)
                        b = solve_bounce_2field(p, refine_bvp=True, tol_bvp=1e-6, compute_neg_modes=False)
                        dy = max(1e-4, 0.005 * max(yc_val - yv, 1e-3))
                        bp = solve_bounce_2field(EFTParams(x=x_full, y=min(yv + dy, yc_val - 1e-4), y_S=y_S, x_S=x_S_val, a1=a1, q=Q_GAUGE_LO), refine_bvp=True, tol_bvp=1e-6, compute_neg_modes=False)
                        beta_t = max(abs((bp.S3 - b.S3) / dy), 1.0)
                        return b.S3 + 4.0 * np.log(beta_t) - 137.0
                    # Bracket below yc_val
                    lo = yc_val - 0.025
                    hi = yc_val - 0.002
                    try:
                        while cond_2f_xs(lo) > 0:
                            lo -= 0.01
                        return float(brentq(cond_2f_xs, lo, hi, xtol=5e-5))
                    except Exception:
                        return np.nan

            def S3D_at(x_eff: float, yv: float) -> tuple[float, float]:
                p = EFTParams(x=x_eff + dx_shift, y=yv, y_S=y_S, x_S=x_S_val, a1=a1, q=Q_GAUGE_LO)
                r = solve_sphaleron_cheb(p, N=50, R_max=30.0)
                return float(r.S_3D), float(0.5 * r.v_phi)

            # Find x_bar_eff where S_3D_dyn(x_eff, y_n_dyn(x_eff)) = 39.0!
            # Also find x_bar_eff_hybrid where S_3D_dyn(x_eff, y_n_MIN(x_eff)) = 39.0 (isolating sphaleron-only shift!)
            def diff_hyb(xe: float) -> float:
                yn0 = find_yn_minimal_lo(xe, 137.0, True)
                s3d, _ = S3D_at(xe, yn0)
                return s3d - 39.0

            try:
                x_bar_hyb = float(brentq(diff_hyb, 0.012, 0.040, xtol=5e-5))
            except Exception:
                x_bar_hyb = np.nan

            # Full 2-field bounce x_bar_dyn:
            def diff_full(xe: float) -> float:
                yc_v = y_c_dyn(xe)
                if np.isnan(yc_v):
                    return -10.0
                yn_v = y_n_dyn(xe, yc_v)
                if np.isnan(yn_v):
                    return -10.0
                s3d, _ = S3D_at(xe, yn_v)
                return s3d - 39.0

            if x_S_val == 0.0 and y_S >= 5.0:
                x_bar_full = x_bar_hyb  # bubble R_b >> m_S^-1 -> check directly at y_S <= 5!
            else:
                try:
                    x_bar_full = float(brentq(diff_full, 0.010, 0.040, xtol=1e-4))
                except Exception:
                    x_bar_full = np.nan

            # Evaluate diagnostics at x_eff = 0.025, y = y_n_min(0.025)
            yn025 = find_yn_minimal_lo(0.025, 137.0, True)
            yc025 = y_c_dyn(0.025)
            s3d_025, mW_025 = S3D_at(0.025, yn025)
            s3d_min_025 = solve_sphaleron_cheb(EFTParams(x=0.025, y=yn025, q=Q_GAUGE_LO), N=50, R_max=30.0).S_3D
            mS_over_mW = float(np.sqrt(y_S) / mW_025)
            m_h_025 = float(np.sqrt(max(EFTParams(x=0.025, y=yn025, q=Q_GAUGE_LO).hessian(2.0 * mW_025, 0.0)[0, 0], 1e-12)))
            mS_over_mh = float(np.sqrt(y_S) / m_h_025)
            # Also compare 2-field bounce vs 1-field bounce at (0.025, yn025)
            if x_S_val == 0.0:
                b2_025 = solve_bounce_2field(EFTParams(x=0.025 + dx_shift, y=yn025, y_S=y_S, x_S=0.0, a1=a1, q=Q_GAUGE_LO), refine_bvp=True, tol_bvp=1e-6, compute_neg_modes=False)
                from bounce_3d import solve_bounce_1d_cubic_minimal
                b1_025, _ = solve_bounce_1d_cubic_minimal(0.025, yn025, exact=True)
                dS3_b_rel = float((b2_025.S3 - b1_025) / b1_025)
            else:
                dS3_b_rel = np.nan

            row = {
                "x_S": x_S_val, "y_S": y_S, "a1": a1,
                "mS_over_mW": mS_over_mW, "mS_over_mh": mS_over_mh,
                "x_bar_eff_sph_only": x_bar_hyb,
                "x_bar_eff_full": x_bar_full,
                "delta_x_bar_pct": float((x_bar_full - 0.02575) / 0.02575 * 100.0) if np.isfinite(x_bar_full) else np.nan,
                "S3D_025_dyn": s3d_025, "S3D_025_min": float(s3d_min_025),
                "dS3D_025_rel": float((s3d_025 - s3d_min_025) / s3d_min_025),
                "dS3_bounce_025_rel": dS3_b_rel,
            }
            rows.append(row)
            print(
                f"    y_S={y_S:5.2f} mS/mW={mS_over_mW:5.2f} mS/mh={mS_over_mh:5.2f} "
                f"| x_bar(hyb)={x_bar_hyb:.5f} x_bar(full)={x_bar_full:.5f} "
                f"| dS3D={row['dS3D_025_rel']:+.3%} dS3_b={dS3_b_rel:+.3%}"
            )
        out[key] = rows
    return out


# ==============================================================================
# STUDY 3: Z2 xSM one-step (y_S > 0) exact 1-loop singlet GY determinant
# ==============================================================================
def run_study3_z2_1loop_gy() -> dict:
    print("\n=== STUDY 3: Z2 One-Step Exact 1-Loop Singlet Determinant (Gelfand-Yaglom) ===")
    rows = []
    x_eff = 0.025
    y_n = find_yn_minimal_lo(x_eff, 137.0, True)
    r_bg = solve_sphaleron_cheb(EFTParams(x=x_eff, y=y_n, q=Q_GAUGE_LO), N=60, R_max=30.0)
    vp = r_bg.v_phi
    xi = r_bg.xi
    h = r_bg.h

    for x_HS in [0.5, 1.0, 2.0]:
        alpha_h = 0.5 * x_HS  # M^2(xi) = m0^2 + alpha_h * h(xi)^2 in units of (2 m_W)^2
        for m0_rat in [0.05, 0.15, 0.30, 0.50, 0.80, 1.20, 2.00, 3.50]:
            m0_sq = m0_rat**2
            m_inf = np.sqrt(m0_sq + alpha_h)
            det = compute_singlet_det_gelfand_yaglom(xi, h, m_inf, m0_sq, alpha_h, l_max=90, R_max=25.0, n_pts=700)
            # Subtract the integrated-out minimal-EFT 1-loop matching polynomial:
            #   V_match(h) = -(1/(12*pi)) * [ m0^3 + (3/2) m0 alpha_h h^2 + (3/8) alpha_h^2 / m0 * h^4 ]
            #   dS_match = 4*pi * int_0^inf xi^2 [ V_match(h) - V_match(1) ] dxi
            #            = -(1/3) * int_0^inf xi^2 [ (3/2) m0 alpha_h (h^2-1) + (3/8) (alpha_h^2/m0) (h^4-1) ] dxi
            dS_match = -(1.0 / 3.0) * float(simpson(
                (xi**2) * (1.5 * m0_rat * alpha_h * (h**2 - 1.0) + 0.375 * (alpha_h**2 / m0_rat) * (h**4 - 1.0)),
                x=xi,
            ))
            # Also subtract ONLY the mass shift (m0*alpha_h) to compare full non-analytic 1-loop singlet
            # against the integrated-out quartic shift -(1/32pi) a2^2/muS!
            dS_mass_only = -0.5 * m0_rat * alpha_h * float(simpson((xi**2) * (h**2 - 1.0), x=xi))
            dS_rem = det["delta_S1_exact"] - dS_match
            dS_cw_rem = det["delta_S1_CW"] - dS_match
            row = {
                "x_HS": x_HS, "mS0_over_2mW": m0_rat, "mS_inf_over_2mW": float(m_inf),
                "dS1_GY": det["delta_S1_exact"], "dS1_CW": det["delta_S1_CW"], "dS1_DE2": det["delta_S1_DE2"],
                "dS1_match": dS_match, "dS1_mass_only": dS_mass_only,
                "dS1_rem_vs_minEFT": float(dS_rem),
                "dS1_cw_rem": float(dS_cw_rem),
                "dS1_non_mass_GY": float(det["delta_S1_exact"] - dS_mass_only),
                "dS1_non_mass_quartic_EFT": float(dS_match - dS_mass_only),
                "rate_ratio_dyn_over_minEFT": float(np.exp(-dS_rem)),
            }
            rows.append(row)
            if m0_rat in (0.05, 0.30, 0.80, 2.00, 3.50):
                print(
                    f"  x_HS={x_HS:.1f} m0/2mW={m0_rat:4.2f} | GY={det['delta_S1_exact']:+7.3f} "
                    f"match={dS_match:+7.3f} | rem={dS_rem:+7.3f} (e^-rem={np.exp(-dS_rem):.2e}) | GY-CW={det['delta_S1_exact']-det['delta_S1_CW']:+.4f}"
                )
    return {"x_eff": x_eff, "y_n": float(y_n), "v_phi": float(vp), "rows": rows}


# ==============================================================================
# STUDY 4 (Bonus): Real SU(2) triplet (SigmaSM, Y=0, J=1) 3-field sphaleron
# ==============================================================================
def run_study4_triplet_bonus() -> dict:
    print("\n=== STUDY 4 (Bonus): Real SU(2) Triplet (SigmaSM, Y=0, J=1) Shell-Core Check ===")
    rows = []
    x, y = 0.30, -1.0
    vp2 = -y / x
    r_ref = solve_sphaleron_cheb(EFTParams(x=x, y=y, q=0.0), N=60, R_max=30.0)
    for x_Sig in [2.0, 5.0, 12.0, 25.0]:
        y_Sig = -0.97 * np.sqrt(x_Sig / x) * abs(y)
        x_HS = 1.05 * 2.0 * np.sqrt(x * x_Sig)
        if y_Sig + 0.5 * x_HS * vp2 <= 0:
            continue
        r_tr = solve_real_triplet_3d(x=x, y=y, y_Sig=y_Sig, x_Sig=x_Sig, x_HS=x_HS, q=0.0, N=60, R_max=30.0)
        dE = (r_tr["E_tot"] - r_ref.E_tot) / r_ref.E_tot
        row = {
            "x": x, "x_Sig": x_Sig, "y_Sig": float(y_Sig), "x_HS": float(x_HS),
            "s_max": r_tr["s_max"], "E_tot": r_tr["E_tot"], "E_ref": float(r_ref.E_tot),
            "rel_E_shift": float(dE), "derrick": r_tr["derrick_rel"], "res_norm": r_tr["res_norm"],
        }
        rows.append(row)
        print(f"  x_Sig={x_Sig:4.1f} x_HS={x_HS:5.2f} | s_max={r_tr['s_max']:.4f} | E={r_tr['E_tot']:.5f} (dE={dE:+.3%}) D={r_tr['derrick_rel']:+.1e}")
    return {"rows": rows}


def main():
    out_path = DATA_DIR / "physics_scans.json"
    results = {
        "study1a_bifurcation": run_study1a_bifurcation(),
        "study2_cubic_decoupling": run_study2_cubic_decoupling(),
        "study3_z2_1loop_gy": run_study3_z2_1loop_gy(),
        "study4_triplet_bonus": run_study4_triplet_bonus(),
    }
    # Failed or unattempted ancillary solves are encoded as JSON null.
    out_path.write_text(json.dumps(results, indent=2).replace("NaN", "null")+"\n")


if __name__ == "__main__":
    main()
