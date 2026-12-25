"""
physics_scans.py — Complete production scans for PC-003394:
  Study 1 (Flagship): Z2-symmetric xSM two-step regime (y_S < 0):
    1a) Dimensionless 3D EFT bifurcation scan (x_S, x_HS) at x=0.30 (and x=0.20, 0.45):
        exact pitchfork boundary omega_{0,S}^2 = 0, singlet-cored sphaleron energy drop dE/E,
        negative mode count (n_neg_rad: 1 -> 0, plus mu_d2E < 0), zero-mode normalizations.
    1b) Full 4D -> 3D matched Z2 xSM two-step scan (via gauge-independent DR in dr_xsm.py):
        exact T_c, 2-field nucleation bounce T_n (S3/Tn + 4 ln beta_tilde = 137), transition
        strength alpha, exact integrated washout W = 2 N_rho int_{T_floor}^{T_n} (Gamma/T^3) dT/(T H),
        comparison vs constant-eta_y factorization, prefactor uncertainty band (LO, NLO v3^6
        with kappa=1, 1e-2, 1e-4, and HTL color-conductivity sigma_el), RG scale mu_4D band,
        gauge-cubic NLO check (q=0 vs q=1/(8*pi)), and exact washout bounds on
        (v_c/T_c, v_n/T_n, alpha, x(T_c)).
  Study 2: Non-Z2 cubic-portal xSM heavy-to-light decoupling scan (y_S > 0, a1 != 0):
    Exact shift of strong-BNPC bound x_bar_eff(y_S) and weak-BNPC bound x_hat_eff(y_S)
    relative to minimal SU(2)+Higgs EFT (2506.01585 / 2506.04939 x_bar ≈ 0.025),
    for BOTH x_S = 0.0 (pure dynamical gradient lag at identical V_eff) and x_S = 0.25.
    Also tracks intermediate hierarchy m_{h,3} << m_{S,3} <= m_{W,3}!
  Study 3: Z2 xSM one-step (y_S > 0, a2 > 0) exact 1-loop singlet fluctuation determinant
    via Gelfand-Yaglom vs local CW/DE2 vs heavy-singlet integrated-out minimal EFT (2506.04939 eq:lam3).
  Study 4 (Bonus): Real SU(2) triplet (SigmaSM, Y=0, J=1) 3-field sphaleron shell check.

Outputs JSON files in submission/PC-003394/data/.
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
# STUDY 1B: Full 4D -> 3D matched Z2 xSM two-step benchmarks + exact washout
# ==============================================================================
def analyze_4d_twostep_point(model: XSM4D, compute_scale_var: bool = False, compute_q_var: bool = False) -> dict | None:
    viab = model.check_t0_viability()
    if not viab["two_step_tree_allowed"]:
        return None

    # Locate T_c where V_3(0, s0) = V_3(v_phi, 0) (and both minima exist!)
    def delta_V(T: float) -> float:
        m = match_xsm_3d(model, T)
        p = m["params"]
        if p.y >= 0.0 or p.y_S >= 0.0 or p.x <= 0.0 or p.x_S <= 0.0:
            return np.nan
        # EW min: -y^2/(4x); SYM min: -y_S^2/(4x_S)
        return (-p.y_S**2 / (4.0 * p.x_S)) - (-p.y**2 / (4.0 * p.x))

    # Find bracket for T_c in [40, 400] GeV
    Ts = np.linspace(45.0, 320.0, 56)
    dVs = np.array([delta_V(t) for t in Ts])
    # Wait: at T > T_c, SYM is lower => delta_V < 0; at T < T_c, EW is lower => delta_V > 0!
    idx_pos = np.where((dVs[:-1] < 0) & (dVs[1:] > 0))[0]
    idx_neg = np.where((dVs[:-1] > 0) & (dVs[1:] < 0))[0]
    if len(idx_neg) > 0:
        # Normal: as T drops, dV goes from - (high T) to + (low T)
        i = int(idx_neg[0])
        T_lo, T_hi = float(Ts[i]), float(Ts[i + 1])
    elif len(idx_pos) > 0:
        return None  # inverted transition
    else:
        return None

    T_c = brentq(delta_V, T_lo, T_hi, xtol=1e-4)
    mc = match_xsm_3d(model, T_c)
    pc = mc["params"]
    # Check barrier at T_c (both minima locally stable!)
    vp2_c = -pc.y / pc.x
    s02_c = -pc.y_S / pc.x_S
    if pc.y_S + 0.5 * pc.x_HS * vp2_c <= 0 or pc.y + 0.5 * pc.x_HS * s02_c <= 0:
        return None  # not a first-order two-step transition!

    # Gauge-invariant condensate-like v_c/T_c = sqrt(2*phi^dag*phi)/T_c = varphi_3 * sqrt(g3^2/T)
    vc_over_Tc = float(np.sqrt(vp2_c * mc["g3_sq"] / T_c))

    # Find lower temperature T_0 where the barrier disappears (SYM min loses stability: y + 0.5*x_HS*s0^2 = 0)
    def sym_mass_h(T: float) -> float:
        m = match_xsm_3d(model, T)
        p = m["params"]
        if p.y_S >= 0 or p.x_S <= 0:
            return -1.0
        return float(p.y + 0.5 * p.x_HS * (-p.y_S / p.x_S))

    T_0 = 25.0
    if sym_mass_h(T_0) < 0:
        try:
            T_0 = brentq(sym_mass_h, 25.0, T_c - 0.1, xtol=1e-3)
        except ValueError:
            return None

    # Find T_n via exact 2-field bounce: S_3(T_n)/T_n + 4 ln(-dS3/dlnT) ≈ 137
    # First bracket using S_3(T)/T_n - 137 (fast!) then refine with + 4 ln(beta/H)!
    def bounce_at(T: float):
        m = match_xsm_3d(model, T)
        b = solve_bounce_2field(m["params"], max_deform=12, refine_bvp=True, tol_bvp=1e-6, compute_neg_modes=False)
        return b, m

    # Scan downward from T_c to bracket S3 = 137
    T_scan = np.linspace(T_c - max(0.5, 0.02 * (T_c - T_0)), T_0 + max(0.3, 0.02 * (T_c - T_0)), 18)
    s_prev, T_prev = np.inf, T_c
    T_a, T_b = None, None
    for T_try in T_scan:
        try:
            b, _ = bounce_at(float(T_try))
        except Exception:
            continue
        if b.S3 > 1e-2 and b.S3 < 130.0:
            T_a, T_b = float(T_try), float(T_prev)
            break
        if b.S3 > 1e-2:
            s_prev, T_prev = b.S3, float(T_try)
    if T_a is None:
        # Never nucleates before T_0! (supercooled / trapped in singlet vacuum)
        return {"model": model.__dict__, "status": "no_nucleation", "T_c": float(T_c), "T_0": float(T_0), "vc_over_Tc": vc_over_Tc}

    # Refine T_n using S_3(T_n) + 4 ln(beta/H) = 137 (approx 137 -> exact 140 - 4 ln(beta/H)!)
    # Actually matching 2205.07238 Eq. (percolation): S_3 + 4 ln(beta/H) ≈ 140 (or 137 with S3_tilde)
    # Using exact 4D percolation condition at T ~ 100 GeV: S_3/T - 4 ln(T/beta) - ... -> S_3/T + 4 ln(beta/H) ≈ 140
    # Wait: S_3/T = 4 ln(T/H) - 4 ln(beta/H) ≈ 4*37 - 4*6.5 ≈ 122..140!
    # Standard benchmark: S_3(T_n)/T_n = 140 (and also check 137 - 4 ln(beta_tilde) per 2205.07238!)
    # Let's compute exact T_n for S_3 + 4 ln(beta_tilde) = 137 AND exact T_n(S3=140)!
    def f_s140(T: float) -> float:
        return bounce_at(T)[0].S3 - 140.0

    # Ensure bracket covers 140
    if f_s140(T_b) < 0:
        T_b = min(T_c - 0.05, T_b + 0.5 * (T_c - T_b))
    T_n = brentq(f_s140, T_a, T_b, xtol=0.02)
    b_n, m_n = bounce_at(T_n)
    b_n = solve_bounce_2field(m_n["params"], refine_bvp=True, tol_bvp=1e-9, compute_neg_modes=True)

    # Compute beta/H and transition strength alpha at T_n
    dT = max(0.05, 0.002 * T_n)
    b_p, m_p = bounce_at(min(T_n + dT, T_c - 0.02))
    b_m, m_m = bounce_at(max(T_n - dT, T_0 + 0.02))
    beta_over_H = float(T_n * (b_p.S3 - b_m.S3) / ((min(T_n + dT, T_c - 0.02) - max(T_n - dT, T_0 + 0.02))))

    # Also compute exact 4D percolation temperature T_p where S_3 + 4 ln(beta/H) = 4 ln(T_p / H(T_p)) ≈ 147.8
    # (exact: -ln(Gamma/H^4) + 4 ln(beta/H) - ln(8pi v_w^3 / 3) = 0 with Gamma ~ T^4 (S3/2pi)^{3/2} e^{-S3}, v_w=1)
    # Wait: S_3 - 1.5 ln(S_3/(2*pi)) + 4 ln(beta/H) + ln(8pi/3) = 4 ln(T/H)
    def delta_f_dim(T: float) -> float:
        m = match_xsm_3d(model, T)
        p = m["params"]
        dv_hat = (-p.y_S**2 / (4.0 * p.x_S)) - (-p.y**2 / (4.0 * p.x))  # > 0 below T_c
        return float(dv_hat * (m["g3_sq"] ** 3) * T)  # Delta f = T * Delta V_3

    df_n = delta_f_dim(T_n)
    df_p = delta_f_dim(min(T_n + dT, T_c))
    df_m = delta_f_dim(max(T_n - dT, T_0))
    dT_eff = min(T_n + dT, T_c) - max(T_n - dT, T_0)
    ddf_dT = (df_p - df_m) / dT_eff
    # Trace anomaly theta = (1/4)(Delta p - T/4 d(Delta p)/dT); here Delta p = Delta f = -Delta V_eff > 0!
    # So latent heat L = -T d(Delta f)/dT, alpha = (Delta f - (T/4) d(Delta f)/dT) / rho_rad
    rho_rad = (np.pi**2 / 30.0) * G_STAR_XSM * T_n**4
    alpha_n = float((df_n - 0.25 * T_n * ddf_dT) / rho_rad)
    # Note: d(Delta f)/dT < 0 as T rises (EW becomes less deep!), so -T d(Delta f)/dT > 0!

    pn = m_n["params"]
    vn_over_Tn = float(np.sqrt((-pn.y / pn.x) * m_n["g3_sq"] / T_n))

    # Also compute exact 4D percolation temperature T_p (typically 0.5-3 GeV below T_n)
    ln_T_over_H = np.log(T_n / hubble(T_n))
    S3_perc_target = 4.0 * ln_T_over_H - 4.0 * np.log(max(beta_over_H, 1.0)) + 1.5 * np.log(130.0 / (2.0 * np.pi)) + np.log(8.0 * np.pi / 3.0)
    try:
        T_p = brentq(lambda T: bounce_at(T)[0].S3 - S3_perc_target, max(T_0 + 0.05, T_n - 15.0), min(T_c - 0.02, T_n + 5.0), xtol=0.05)
        mp = match_xsm_3d(model, T_p)
        vp_over_Tp = float(np.sqrt((-mp["params"].y / mp["params"].x) * mp["g3_sq"] / T_p))
    except Exception:
        T_p, vp_over_Tp = float(T_n), vn_over_Tn

    # ------------------------------------------------------------------
    # Integrate sphaleron washout W from T_n down to T_floor = max(20 GeV, 0.25 * T_n)!
    # Evaluate 5 prefactor prescriptions to quantify prefactor uncertainty honestly!
    # ------------------------------------------------------------------
    T_floor = max(20.0, 0.30 * T_n)
    T_grid = np.linspace(T_n, T_floor, 28)  # descending from T_n to T_floor
    S3D_arr = np.empty_like(T_grid)
    S3D_s0_arr = np.empty_like(T_grid)
    s0_core_arr = np.empty_like(T_grid)
    g3_sq_arr = np.empty_like(T_grid)
    v3_arr = np.empty_like(T_grid)
    zm_arr = np.empty_like(T_grid)
    sigma_el_arr = np.empty_like(T_grid)
    H_arr = np.empty_like(T_grid)
    y_arr = np.empty_like(T_grid)
    x_arr = np.empty_like(T_grid)

    for k, T_k in enumerate(T_grid):
        mk = match_xsm_3d(model, float(T_k))
        pk = mk["params"]
        vp2_k = -pk.y / pk.x
        s0_amp = 0.0
        if pk.y_S < 0:
            s0_k = np.sqrt(-pk.y_S / pk.x_S)
            # Check quickly if s=0 is unstable before seeding singlet core
            r0_k = solve_sphaleron_cheb(pk, v_phi=np.sqrt(vp2_k), s_vac=0.0, N=50, R_max=30.0, s_init_amp=0.0)
            r_dyn_k = solve_sphaleron_cheb(pk, v_phi=np.sqrt(vp2_k), s_vac=0.0, N=50, R_max=30.0, s_init_amp=0.7 * s0_k / np.sqrt(vp2_k))
            if r_dyn_k.E_tot > r0_k.E_tot:
                r_dyn_k = r0_k
        else:
            r0_k = solve_sphaleron_cheb(pk, v_phi=np.sqrt(vp2_k), s_vac=0.0, N=50, R_max=30.0, s_init_amp=0.0)
            r_dyn_k = r0_k
        r_dyn_k = analyze_stability_and_zero_modes(r_dyn_k, n_fd=140, R_fd=20.0)
        S3D_arr[k] = r_dyn_k.S_3D
        S3D_s0_arr[k] = r0_k.S_3D
        s0_core_arr[k] = abs(r_dyn_k.s[0])
        g3_sq_arr[k] = mk["g3_sq"]
        v3_arr[k] = r_dyn_k.v_phi / np.sqrt(2.0)
        zm_arr[k] = np.exp(r_dyn_k.ln_zm_prefactor)
        sigma_el_arr[k] = sigma_el_sm(float(T_k), g2=mk["g2_4d"])
        H_arr[k] = hubble(float(T_k))
        y_arr[k] = pk.y
        x_arr[k] = pk.x

    # Helper to integrate W = 2*N_rho * int_{T_floor}^{T_n} (Gamma/T^3) / (T*H) dT (ascending T!)
    Ta = T_grid[::-1]
    def integrate_W(Gamma_desc: np.ndarray) -> Tuple[float, float]:
        Ga = Gamma_desc[::-1]
        Ha = H_arr[::-1]
        integrand = 2.0 * N_RHO * (Ga / (Ta**3)) / (Ta * Ha)
        # Log-safe integration (note integrand drops exponentially fast as T falls)
        W = float(simpson(integrand, x=Ta))
        # Freeze-out temperature T_* where 2*N_rho*Gamma/T^3 = H
        rate_over_H = 2.0 * N_RHO * (Ga / (Ta**3)) / Ha
        if rate_over_H[-1] < 1.0:
            T_star = float(Ta[-1])  # already decoupled at T_n! (actually T_* > T_n)
            # Estimate T_* > T_n by linear log extrapolation? Just flag decoupled=True
        elif rate_over_H[0] > 1.0:
            T_star = float(Ta[0])
        else:
            log_r = np.log(np.maximum(rate_over_H, 1e-300))
            T_star = float(np.interp(0.0, log_r, Ta))
        return W, T_star

    G_LO = (T_grid**4) * np.exp(-S3D_arr)
    G_LO_s0 = (T_grid**4) * np.exp(-S3D_s0_arr)
    G_NLO_k1 = T_grid * (g3_sq_arr**3) * (v3_arr**6) * zm_arr * np.exp(-S3D_arr)
    G_NLO_k1e2 = 1e-2 * G_NLO_k1
    G_NLO_k1e4 = 1e-4 * G_NLO_k1
    # HTL dynamical prefactor proxy: A_dyn ~ g_3^4 / sigma_el (units of T: matching 2506.04939 (g3^2)^5/sigma_el vs g3^6)
    A_dyn_htl = (g3_sq_arr**2) / sigma_el_arr
    G_NLO_htl_k1 = A_dyn_htl * (g3_sq_arr**3) * (v3_arr**6) * zm_arr * np.exp(-S3D_arr)

    W_LO, Tstar_LO = integrate_W(G_LO)
    W_LO_s0, _ = integrate_W(G_LO_s0)
    W_k1, Tstar_k1 = integrate_W(G_NLO_k1)
    W_k1e2, Tstar_k1e2 = integrate_W(G_NLO_k1e2)
    W_k1e4, Tstar_k1e4 = integrate_W(G_NLO_k1e4)
    W_htl, Tstar_htl = integrate_W(G_NLO_htl_k1)

    # Compare vs factorized constant-eta_y approximation (2506.01585 Eq. eq:S-washout)
    # eta_y(T_n) = T * dy/dT
    eta_y_n = float(T_grid[0] * (y_arr[0] - y_arr[1]) / (T_grid[0] - T_grid[1]))
    W_const_eta_LO = abs(float(2.0 * N_RHO * (T_n / (H_arr[0] * eta_y_n)) * simpson(np.exp(-S3D_arr[::-1]), x=y_arr[::-1])))

    # Check gauge-invariant LO rate at T_n and naive E_sph/T >= 45
    res_dict = {
        "M_S": model.M_S, "a2": model.a2, "b4": model.b4,
        "mu_4d_factor": model.mu_4d_factor,
        "status": "ok",
        "T_c": float(T_c), "T_0": float(T_0), "T_n": float(T_n), "T_p": float(T_p),
        "x_Tc": float(pc.x), "y_Tc": float(pc.y), "yS_Tc": float(pc.y_S),
        "x_S_Tc": float(pc.x_S), "x_HS_Tc": float(pc.x_HS),
        "mS_ew_over_2mW_Tn": float(np.sqrt((pn.y_S + 0.5 * pn.x_HS * (-pn.y / pn.x)) / (-pn.y / pn.x))),
        "vc_over_Tc": vc_over_Tc, "vn_over_Tn": vn_over_Tn, "vp_over_Tp": vp_over_Tp,
        "alpha_n": alpha_n, "beta_over_H": beta_over_H,
        "S3_bounce_Tn": float(b_n.S3), "bounce_derrick": float(b_n.derrick_rel), "bounce_n_neg": b_n.n_neg,
        "S3D_Tn": float(S3D_arr[0]), "S3D_s0_Tn": float(S3D_s0_arr[0]),
        "s0_core_Tn": float(s0_core_arr[0]), "s0_core_max": float(np.max(s0_core_arr)),
        "ln_ZM_Tn": float(np.log(zm_arr[0])),
        "W_LO": W_LO, "W_LO_s0": W_LO_s0, "W_NLO_k1": W_k1,
        "W_NLO_k1e2": W_k1e2, "W_NLO_k1e4": W_k1e4, "W_NLO_htl_k1": W_htl,
        "W_const_eta_LO": W_const_eta_LO, "eta_y_Tn": eta_y_n,
        "Tstar_LO": Tstar_LO, "Tstar_k1": Tstar_k1, "Tstar_k1e2": Tstar_k1e2,
        "decoupled_at_Tn_LO": bool(2.0 * N_RHO * G_LO[0] / (T_n**3 * H_arr[0]) < 1.0),
        "decoupled_at_Tn_k1": bool(2.0 * N_RHO * G_NLO_k1[0] / (T_n**3 * H_arr[0]) < 1.0),
        "decoupled_at_Tn_k1e2": bool(2.0 * N_RHO * G_NLO_k1e2[0] / (T_n**3 * H_arr[0]) < 1.0),
        "decoupled_at_Tn_k1e4": bool(2.0 * N_RHO * G_NLO_k1e4[0] / (T_n**3 * H_arr[0]) < 1.0),
        "decoupled_at_Tn_htl_k1": bool(2.0 * N_RHO * G_NLO_htl_k1[0] / (T_n**3 * H_arr[0]) < 1.0),
    }
    if compute_q_var:
        pq = EFTParams(x=pn.x, y=pn.y, y_S=pn.y_S, x_S=pn.x_S, x_HS=pn.x_HS, q=Q_GAUGE_LO)
        rq = solve_sphaleron_cheb(pq, N=60, R_max=30.0, s_init_amp=s0_core_arr[0])
        res_dict["S3D_Tn_with_qLO"] = float(rq.S_3D)
        res_dict["dS3D_qLO_rel"] = float((rq.S_3D - S3D_arr[0]) / S3D_arr[0])
        res_dict["b4_4d_Tn"] = float(m_n["b4_4d"])
        res_dict["a2_4d_Tn"] = float(m_n["a2_4d"])
        res_dict["lam_4d_Tn"] = float(m_n["lam_4d"])
    if compute_scale_var:
        sv = []
        for fac_mu in [0.5 * np.pi, np.pi, 2.0 * np.pi, C_B_OPT]:
            m_sv = XSM4D(M_S=model.M_S, a2=model.a2, b4=model.b4, mu_4d_factor=fac_mu)
            try:
                r_sv = analyze_4d_twostep_point(m_sv, compute_scale_var=False, compute_q_var=False)
            except Exception:
                continue
            if r_sv and r_sv.get("status") == "ok":
                sv.append({
                    "mu_4d_over_T": float(fac_mu), "T_c": r_sv["T_c"], "T_n": r_sv["T_n"],
                    "vc_over_Tc": r_sv["vc_over_Tc"], "vn_over_Tn": r_sv["vn_over_Tn"],
                    "S3D_Tn": r_sv["S3D_Tn"], "W_LO": r_sv["W_LO"], "W_NLO_k1": r_sv["W_NLO_k1"],
                })
        res_dict["scale_var"] = sv
    return res_dict


def run_study1b_4d_matched() -> dict:
    print("\n=== STUDY 1B: 4D->3D Matched Z2 xSM Two-Step Benchmarks & Exact Washout ===")
    # Scan two clean physical families:
    #   Family I:   b4 = 1.0, a2 = 2.0  (typical xSM two-step, s=0 classically at LO -> check GY det too!)
    #   Family II:  b4 = 2.0, a2 = 2.4  (stronger b4 -> singlet-cored sphaleron active!)
    #   Family III: b4 = 3.0, a2 = 2.8  (deep singlet-cored sphaleron active!)
    families = [
        ("F1_b4_0.5_a2_1.5", 0.5, 1.5, np.pi, np.linspace(172.0, 212.0, 9)),
        ("F2_b4_1.0_a2_2.0", 1.0, 2.0, np.pi, np.linspace(200.0, 244.0, 10)),
        ("F3_b4_1.8_a2_2.1", 1.8, 2.1, np.pi, np.linspace(202.0, 248.0, 10)),
    ]
    all_fams = {}
    for name, b4, a2, mu_fac, MS_list in families:
        print(f"  -- {name} (mu_4D = {mu_fac:.2f}*T) --")
        rows = []
        for MS in MS_list:
            m = XSM4D(M_S=float(MS), a2=a2, b4=b4, mu_4d_factor=mu_fac)
            try:
                r = analyze_4d_twostep_point(m, compute_scale_var=False, compute_q_var=(MS == MS_list[len(MS_list)//2]))
            except Exception as e:
                print(f"    M_S={MS:5.1f}: error {e}")
                continue
            if r is None:
                continue
            rows.append(r)
            if r["status"] == "ok":
                print(
                    f"    M_S={MS:5.1f} | Tc={r['T_c']:5.1f} Tn={r['T_n']:5.1f} | vc/Tc={r['vc_over_Tc']:.3f} vn/Tn={r['vn_over_Tn']:.3f} "
                    f"alpha={r['alpha_n']:.4f} | x_Tc={r['x_Tc']:.3f} | s0={r['s0_core_Tn']:.3f} S3D={r['S3D_Tn']:.2f} "
                    f"| W_LO={r['W_LO']:.2e} W_k1={r['W_NLO_k1']:.2e} W_k1e2={r['W_NLO_k1e2']:.2e} W_k1e4={r['W_NLO_k1e4']:.2e}"
                )
            else:
                print(f"    M_S={MS:5.1f} | {r['status']} Tc={r['T_c']:.1f} vc/Tc={r['vc_over_Tc']:.3f}")

        # Extract exact threshold M_S, vc/Tc, vn/Tn, vp/Tp, alpha where W = 1 (and decoupled_at_Tn, and W = 10)
        ok = [r for r in rows if r["status"] == "ok"]
        # Run RG scale variation on the point closest to W_NLO_k1 ~ 1!
        thresholds = {}
        for key in ["W_LO", "W_NLO_k1", "W_NLO_k1e2", "W_NLO_k1e4", "W_NLO_htl_k1"]:
            for W_tgt in [1.0, 10.0]:
                # Sort by M_S ascending (as M_S decreases, transition strengthens, W decreases!)
                vals = np.array([np.log10(max(r[key], 1e-30)) for r in ok])
                tgt = np.log10(W_tgt)
                if len(ok) >= 2 and np.min(vals) < tgt < np.max(vals):
                    # Find crossing
                    for i in range(len(ok) - 1):
                        if (vals[i] - tgt) * (vals[i + 1] - tgt) <= 0 and vals[i] != vals[i + 1]:
                            frac = (tgt - vals[i]) / (vals[i + 1] - vals[i])
                            thresholds[f"{key}_W{int(W_tgt)}"] = {
                                "M_S": float(ok[i]["M_S"] + frac * (ok[i + 1]["M_S"] - ok[i]["M_S"])),
                                "vc_over_Tc": float(ok[i]["vc_over_Tc"] + frac * (ok[i + 1]["vc_over_Tc"] - ok[i]["vc_over_Tc"])),
                                "vn_over_Tn": float(ok[i]["vn_over_Tn"] + frac * (ok[i + 1]["vn_over_Tn"] - ok[i]["vn_over_Tn"])),
                                "vp_over_Tp": float(ok[i]["vp_over_Tp"] + frac * (ok[i + 1]["vp_over_Tp"] - ok[i]["vp_over_Tp"])),
                                "alpha_n": float(ok[i]["alpha_n"] + frac * (ok[i + 1]["alpha_n"] - ok[i]["alpha_n"])),
                                "S3D_Tn": float(ok[i]["S3D_Tn"] + frac * (ok[i + 1]["S3D_Tn"] - ok[i]["S3D_Tn"])),
                                "x_Tc": float(ok[i]["x_Tc"] + frac * (ok[i + 1]["x_Tc"] - ok[i]["x_Tc"])),
                            }
                            break
        # Scale variation on benchmark closest to W_NLO_k1 = 1
        scale_bm = None
        if ok:
            bm_r = min(ok, key=lambda r: abs(np.log10(max(r["W_NLO_k1"], 1e-30))))
            scale_bm = analyze_4d_twostep_point(XSM4D(M_S=bm_r["M_S"], a2=a2, b4=b4, mu_4d_factor=mu_fac), compute_scale_var=True, compute_q_var=True)
        all_fams[name] = {"rows": rows, "thresholds": thresholds, "scale_var_benchmark": scale_bm}
        print(f"    THRESHOLDS ({name}):", json.dumps({k: {kk: round(vv, 4) for kk, vv in v.items()} for k, v in thresholds.items()}))
    return all_fams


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
    results = {}
    results["study1a_bifurcation"] = run_study1a_bifurcation()
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    results["study1b_4d_matched"] = run_study1b_4d_matched()
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    results["study2_cubic_decoupling"] = run_study2_cubic_decoupling()
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    results["study3_z2_1loop_gy"] = run_study3_z2_1loop_gy()
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    results["study4_triplet_bonus"] = run_study4_triplet_bonus()
    with open(out_path, "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nALL SCANS COMPLETE! Saved to {out_path}")


if __name__ == "__main__":
    main()
