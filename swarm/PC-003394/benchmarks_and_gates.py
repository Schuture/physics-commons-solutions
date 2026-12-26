"""
benchmarks_and_gates.py — Gate all solvers against published benchmarks, convergence tables,
Derrick virial identities, negative-mode counts, zero-mode normalizations, and decoupling limits.

Outputs:
  data/benchmarks.json
  Formatted summary printed to stdout.
"""

from __future__ import annotations

import os
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import json
from pathlib import Path
import numpy as np

from sphaleron_3d import (
    EFTParams,
    Q_GAUGE_LO,
    solve_sphaleron_cheb,
    solve_sphaleron_bvp,
    analyze_stability_and_zero_modes,
    solve_htm_minimal_cheb,
    compute_singlet_det_gelfand_yaglom,
)
from bounce_3d import (
    find_yn_minimal_lo,
    solve_bounce_2field,
)

DATA_DIR = Path(__file__).resolve().parent / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)


def run_all_benchmarks() -> dict:
    out = {}

    # ------------------------------------------------------------------
    # GATE 1: 2307.04713 Table 1 (SM and minimal HTM rho3=1e-3, plus large-rho3 limit 1.32)
    # ------------------------------------------------------------------
    print("=== GATE 1: 2307.04713 Table 1 (SM & minimal HTM) ===")
    tab1_ref = [
        (0.0,   1.5395, 1.5391),
        (0.001, 1.5651, 1.5646),
        (0.01,  1.6389, 1.6382),
        (0.1,   1.7994, 1.7985),
        (0.2,   1.8695, 1.8684),
        (0.5,   1.9766, 1.9754),
        (1.0,   2.0659, 2.0646),
        (2.0,   2.1589, 2.1574),
        (5.0,   2.2800, 2.2785),
        (10.0,  2.3647, 2.3639),
    ]
    g1_rows = []
    for rho1, e_sm_ref, e_htm_ref in tab1_ref:
        # SM: pure doublet, y = -rho1 (so v_phi = 1!), q = 0, x_HS = 0 (use algebraic map for rho1<=0.01 Coulomb tail!)
        p_sm = EFTParams(x=rho1, y=-rho1 if rho1 > 0 else 0.0, y_S=10.0, x_S=0.25, x_HS=0.0, q=0.0)
        map_sm = "algebraic" if rho1 <= 0.01 else "linear"
        r_sm = solve_sphaleron_cheb(p_sm, v_phi=1.0, s_vac=0.0, N=60, R_max=30.0, mapping=map_sm, map_L=4.0)
        # HTM with rho1_htm = rho1 + 0.05, rho2 = 0.05 (so rho1 - rho2 = rho1), rho3 = 1e-3
        # For large rho1=10, use smaller R_max=20 so Chebyshev resolves sharper Higgs core without overshoot
        r_htm = solve_htm_minimal_cheb(rho1=rho1 + 0.05, rho2=0.05, rho3=1e-3, N=70 if rho1 >= 5 else 60, R_max=60.0 if rho1 <= 0.01 else (20.0 if rho1 >= 5 else 30.0))
        err_sm = abs(r_sm.E_tot - e_sm_ref) / e_sm_ref
        err_htm = abs(r_htm["E_tot"] - e_htm_ref) / e_htm_ref
        row = {
            "rho1": rho1,
            "E_SM_ours": round(r_sm.E_tot, 6),
            "E_SM_2307": e_sm_ref,
            "rel_err_SM": float(err_sm),
            "derrick_SM": float(r_sm.derrick_rel),
            "E_HTM_ours": round(r_htm["E_tot"], 6),
            "E_HTM_2307": e_htm_ref,
            "rel_err_HTM": float(err_htm),
            "derrick_HTM": float(r_htm["derrick_rel"]),
        }
        g1_rows.append(row)
        print(
            f"  rho1={rho1:5.3f} | SM={r_sm.E_tot:.5f} (ref {e_sm_ref:.4f}, err={err_sm:.2e}, D={r_sm.derrick_rel:.1e}) "
            f"| HTM={r_htm['E_tot']:.5f} (ref {e_htm_ref:.4f}, err={err_htm:.2e}, D={r_htm['derrick_rel']:.1e})"
        )
    # Large rho3 limit
    r_lg = solve_htm_minimal_cheb(rho1=0.306, rho2=0.1, rho3=100.0, N=60, R_max=30.0)
    print(f"  HTM large rho3=100: E_tot={r_lg['E_tot']:.5f} (2307.04713 ref ≈ 1.32, D={r_lg['derrick_rel']:.1e})")
    out["gate1_2307_table1"] = g1_rows
    out["gate1_htm_large_rho3"] = r_lg

    # ------------------------------------------------------------------
    # GATE 2: 2506.01585 crossover fit eq:fit-crossover, FOPT C_sph ≈ 29, zero modes, y_c/y_n/y_f
    # ------------------------------------------------------------------
    print("\n=== GATE 2: 2506.01585 Minimal EFT Crossover, FOPT C_sph≈29, Zero Modes, BNPC ===")
    A, B, C, D = 26.12, -2.145, 0.4237, 0.00717
    g2_cross = []
    for xv in [0.01, 0.025, 0.05, 0.1, 0.2, 0.29, 0.5, 1.0]:
        p = EFTParams(x=xv, y=-xv, y_S=10.0, x_HS=0.0, q=0.0)
        r = solve_sphaleron_cheb(p, v_phi=1.0, s_vac=0.0, N=60, R_max=30.0)
        r = analyze_stability_and_zero_modes(r, n_fd=220, R_fd=25.0)
        c_fit = A + B * (xv**C) * np.log(D * xv)
        rel = abs(r.C_sph - c_fit) / r.C_sph
        row = {
            "x": xv,
            "C_sph_ours": float(r.C_sph),
            "C_sph_fit_2506": float(c_fit),
            "rel_err": float(rel),
            "derrick": float(r.derrick_rel),
            "mu_d2E": float(r.mu_d2E),
            "n_neg_rad": r.n_neg_rad,
            "N_tr_vphi": r.N_tr_vphi,
            "N_rot_vphi": r.N_rot_vphi,
            "ln_zm_v3": r.ln_zm_prefactor,
        }
        g2_cross.append(row)
        print(
            f"  x={xv:5.3f} | C_sph={r.C_sph:.4f} (fit {c_fit:.4f}, err={rel:.2e}) "
            f"| n_neg_rad={r.n_neg_rad} | d2E/dmu2={r.mu_d2E:.2f} | N_tr={r.N_tr_vphi:.3f} N_rot={r.N_rot_vphi:.3f} lnZM_v3={r.ln_zm_prefactor:.3f}"
        )
    out["gate2_crossover"] = g2_cross

    # First-order cubic potential C_sph(x, y) around y_c(x) and y_n(x)
    g2_fopt = []
    for xv in [0.015, 0.020, 0.025, 0.030, 0.036, 0.050]:
        yc = Q_GAUGE_LO**2 / (2.0 * xv)
        for frac in [1.0, 0.6, 0.0]:
            yv = frac * yc
            p = EFTParams(x=xv, y=yv, q=Q_GAUGE_LO)
            r = solve_sphaleron_cheb(p, N=60, R_max=30.0)
            g2_fopt.append({
                "x": xv, "y": float(yv), "y_over_yc": frac,
                "v_phi": float(r.v_phi), "v3": float(r.v_phi / np.sqrt(2.0)),
                "C_sph": float(r.C_sph), "S_3D": float(r.S_3D),
                "S_3D_approx_29v3": float(29.0 * r.v_phi / np.sqrt(2.0)),
                "rel_diff_29": float((r.C_sph - 29.0) / 29.0),
                "derrick": float(r.derrick_rel),
            })
            print(f"  FOPT x={xv:.3f} y/yc={frac:.1f} | C_sph={r.C_sph:.4f} (diff vs 29: {(r.C_sph-29)/29:+.2%}) | S_3D={r.S_3D:.3f} | D={r.derrick_rel:.1e}")
    out["gate2_fopt_Csph"] = g2_fopt

    # Reproduce y_c(x), y_n(x), y_f(x) and intersection x_bar ≈ 0.025!
    print("\n  Reproducing 2506.01585 / 2506.04939 (y_c, y_n, y_f) curves:")
    g2_curves = []
    for xv in [0.015, 0.020, 0.023, 0.025, 0.027, 0.030, 0.033, 0.036, 0.040, 0.050]:
        yc = Q_GAUGE_LO**2 / (2.0 * xv)
        yn_137 = find_yn_minimal_lo(xv, S3_target=137.0, use_beta_term=True)
        yn_s140 = find_yn_minimal_lo(xv, S3_target=140.0, use_beta_term=False)
        # LO y_f from S_3D = 29 * v_3 = 39  => v_3 = 39/29 => y_f = (3*q_2506*v_3 - 4*x*v_3^2) ...
        # Check: V_LO(r) = y r^2 - q_25 r^3 + x r^4 -> dV/dr = 2y r - 3 q_25 r^2 + 4 x r^3 = 0
        # => y_f = (3 q_25 v3 - 4 x v3^2) / 2
        q25 = 1.0 / (4.0 * np.sqrt(2.0) * np.pi)
        v3_f = 39.0 / 29.0
        yf_lo = 0.5 * (3.0 * q25 * v3_f - 4.0 * xv * v3_f**2)
        # Lattice fit from 2506.04939 Fig. yp_yf_yc caption: y_f = -5.65*x + 0.164
        yf_lat = -5.65 * xv + 0.164
        # Compare S_3D at lattice y_f for x = 0.025 against 2508.09989 Eq. (fitSph):
        # ln Gamma_hat = 377*y - 42.1 (at x=0.025)
        row = {
            "x": xv, "y_c_LO": float(yc),
            "y_n_137_beta": float(yn_137), "y_n_S140": float(yn_s140),
            "y_f_LO_39": float(yf_lo), "y_f_lat_2506": float(yf_lat),
            "diff_yn_yf_LO": float(yn_137 - yf_lo),
        }
        g2_curves.append(row)
        print(f"    x={xv:.3f} | yc={yc:.5f} | yn(137+4lnb)={yn_137:.5f} | yf_LO(39)={yf_lo:.5f} | yf_lat={yf_lat:.5f}")
    # Solve exact intersection x_bar where y_n(x) = y_f_LO(x)
    from scipy.optimize import brentq
    q25 = 1.0 / (4.0 * np.sqrt(2.0) * np.pi)
    v3_f = 39.0 / 29.0
    x_bar_lo = brentq(lambda xv: find_yn_minimal_lo(xv, 137.0, True) - 0.5 * (3.0 * q25 * v3_f - 4.0 * xv * v3_f**2), 0.020, 0.032)
    # Also exact C_sph(x, y_f) instead of 29
    def diff_exact_csph(xv):
        yn = find_yn_minimal_lo(xv, 137.0, True)
        p = EFTParams(x=xv, y=yn, q=Q_GAUGE_LO)
        r = solve_sphaleron_cheb(p, N=50, R_max=30.0)
        return r.S_3D - 39.0
    x_bar_exact = brentq(diff_exact_csph, 0.020, 0.032)
    # Also compare at x=0.025 with 2508.09989 Eq. (fitSph): ln Gamma_hat = 377*y - 42.1
    # Check slope d(-S_3D)/dy at x=0.025, y = y_f_lat(0.025) = 0.02275:
    yf025 = -5.65 * 0.025 + 0.164
    r_p = solve_sphaleron_cheb(EFTParams(x=0.025, y=yf025 + 1e-4, q=Q_GAUGE_LO), N=50, R_max=30.0)
    r_m = solve_sphaleron_cheb(EFTParams(x=0.025, y=yf025 - 1e-4, q=Q_GAUGE_LO), N=50, R_max=30.0)
    slope_lo = -(r_p.S_3D - r_m.S_3D) / 2e-4
    r_025 = solve_sphaleron_cheb(EFTParams(x=0.025, y=yf025, q=Q_GAUGE_LO), N=50, R_max=30.0)
    ln_gamma_hat_lat = 377.0 * yf025 - 42.1
    print(f"  => Intersection x_bar (29*v3=39): {x_bar_lo:.5f} | exact S_3D=39: {x_bar_exact:.5f} (2506.01585: 0.025, 2506.04939: 0.0251)")
    print(f"  => x=0.025, y={yf025:.5f}: d(-S_3D)/dy={slope_lo:.1f} (2508.09989 fitSph slope: 377±9) | -S_3D={-r_025.S_3D:.2f} vs lnGhat_lat={ln_gamma_hat_lat:.2f}")
    out["gate2_curves"] = g2_curves
    out["gate2_x_bar_lo_29"] = float(x_bar_lo)
    out["gate2_x_bar_exact_39"] = float(x_bar_exact)
    out["gate2_fitSph_check"] = {
        "x": 0.025, "y": float(yf025),
        "slope_LO": float(slope_lo), "slope_lat": 377.0,
        "neg_S3D_LO": float(-r_025.S_3D), "ln_Gamma_hat_lat": float(ln_gamma_hat_lat),
    }

    # ------------------------------------------------------------------
    # GATE 3: Grid & R_max convergence table + Chebyshev vs solve_bvp (3-field Z2 two-step!)
    # ------------------------------------------------------------------
    print("\n=== GATE 3: 3-Field Z2 Two-Step Convergence (N, R_max, Cheb vs Alg vs solve_bvp) ===")
    # Genuine bifurcated singlet-cored two-step point (s(0) != 0, n_neg_rad drops from 1 -> 0!):
    # At x=0.30, y=-1.0, x_S=12.0, y_S=-6.1348 (just below T_c of two-step transition!), x_HS=4.10
    p_2s = EFTParams(x=0.30, y=-1.00, y_S=-0.97 * np.sqrt(12.0 / 0.30), x_S=12.0, x_HS=4.10, q=0.0)
    s_amp_init = 0.30
    conv_rows = []
    # 1) Linear Chebyshev convergence in N and R_max
    for R_max in [15.0, 25.0, 40.0, 60.0]:
        for N in [30, 50, 70, 90]:
            r = solve_sphaleron_cheb(p_2s, N=N, R_max=R_max, s_init_amp=s_amp_init, mapping="linear")
            conv_rows.append({
                "method": "cheb_linear", "N": N, "R_max": R_max,
                "E_tot": float(r.E_tot), "S_3D": float(r.S_3D),
                "s0": float(r.s[0]), "E_Skin": float(r.E_Skin),
                "derrick_rel": float(r.derrick_rel), "res_norm": float(r.res_norm),
            })
            if R_max in (25.0, 40.0) or N == 70:
                print(f"  cheb_lin N={N:2d} R={R_max:4.1f} | E={r.E_tot:.9f} s(0)={r.s[0]:.6f} D={r.derrick_rel:+.2e} res={r.res_norm:.1e}")
    # 2) Algebraic Chebyshev (no finite R_max cutoff!)
    for N in [40, 60, 80, 100]:
        r_alg = solve_sphaleron_cheb(p_2s, N=N, s_init_amp=s_amp_init, mapping="algebraic", map_L=4.0)
        conv_rows.append({
            "method": "cheb_algebraic", "N": N, "R_max": "inf",
            "E_tot": float(r_alg.E_tot), "S_3D": float(r_alg.S_3D),
            "s0": float(r_alg.s[0]), "E_Skin": float(r_alg.E_Skin),
            "derrick_rel": float(r_alg.derrick_rel), "res_norm": float(r_alg.res_norm),
        })
        print(f"  cheb_alg N={N:3d} R= inf | E={r_alg.E_tot:.9f} s(0)={r_alg.s[0]:.6f} D={r_alg.derrick_rel:+.2e} res={r_alg.res_norm:.1e}")
    # 3) Independent solve_bvp at tightening tolerances & R_max
    r_ref = solve_sphaleron_cheb(p_2s, N=90, R_max=40.0, s_init_amp=s_amp_init, mapping="linear")
    r_ref = analyze_stability_and_zero_modes(r_ref, n_fd=260, R_fd=25.0)
    for tol in [1e-6, 1e-8, 1e-10]:
        r_bvp = solve_sphaleron_bvp(p_2s, xi_min=1e-4, R_max=40.0, n_mesh=200, s_init_amp=s_amp_init, tol=tol)
        diff = abs(r_bvp.E_tot - r_ref.E_tot)
        conv_rows.append({
            "method": "solve_bvp", "N": r_bvp.N_or_pts, "R_max": 40.0, "tol": tol,
            "E_tot": float(r_bvp.E_tot), "S_3D": float(r_bvp.S_3D),
            "s0": float(r_bvp.s[0]), "E_Skin": float(r_bvp.E_Skin),
            "derrick_rel": float(r_bvp.derrick_rel), "res_norm": float(r_bvp.res_norm),
            "diff_vs_cheb90": float(diff),
        })
        print(f"  solve_bvp tol={tol:.0e} pts={r_bvp.N_or_pts:4d} | E={r_bvp.E_tot:.9f} diff={diff:.2e} D={r_bvp.derrick_rel:+.2e}")
    # Check s=0 branch stability vs s!=0 branch stability!
    r_s0 = solve_sphaleron_cheb(p_2s, N=70, R_max=40.0, s_init_amp=0.0, mapping="linear")
    r_s0 = analyze_stability_and_zero_modes(r_s0, n_fd=260, R_fd=25.0)
    print(f"  STABILITY CHECK: s=0 branch E={r_s0.E_tot:.6f}, n_neg_rad={r_s0.n_neg_rad}, min_eig={r_s0.min_rad_eig:.4f}, mu_d2E={r_s0.mu_d2E:.2f}")
    print(f"                   s!=0 branch E={r_ref.E_tot:.6f}, n_neg_rad={r_ref.n_neg_rad}, min_eig={r_ref.min_rad_eig:.4f}, mu_d2E={r_ref.mu_d2E:.2f}")
    print(f"                   Energy shift dE/E = {(r_ref.E_tot - r_s0.E_tot)/r_s0.E_tot:+.4%}")
    out["gate3_convergence"] = conv_rows
    out["gate3_stability"] = {
        "s0_E_tot": float(r_s0.E_tot), "s0_n_neg_rad": r_s0.n_neg_rad, "s0_min_eig": r_s0.min_rad_eig,
        "s_dyn_E_tot": float(r_ref.E_tot), "s_dyn_n_neg_rad": r_ref.n_neg_rad, "s_dyn_min_eig": r_ref.min_rad_eig,
        "s_dyn_mu_d2E": float(r_ref.mu_d2E), "s_dyn_s0": float(r_ref.s[0]),
        "rel_E_shift": float((r_ref.E_tot - r_s0.E_tot) / r_s0.E_tot),
    }

    # Check 2-field bounce on the SAME two-step potential!
    b_res = solve_bounce_2field(p_2s, refine_bvp=True, tol_bvp=1e-9)
    print(f"  2-FIELD BOUNCE: S3={b_res.S3:.6f}, D={b_res.derrick_rel:+.2e}, n_neg={b_res.n_neg}, method={b_res.method}")
    out["gate3_bounce"] = {
        "S3": float(b_res.S3), "T_kin": float(b_res.T_kin), "V_pot": float(b_res.V_pot),
        "derrick_rel": float(b_res.derrick_rel), "n_neg": b_res.n_neg, "method": b_res.method,
    }

    # ------------------------------------------------------------------
    # GATE 4: Zero-portal limit (a2=0, a1=0) and heavy-singlet decoupling limit (y_S -> inf)
    # ------------------------------------------------------------------
    print("\n=== GATE 4: Zero-Portal & Heavy-Singlet Decoupling Limits ===")
    # 4a) Zero portal x_HS = 0, a1 = 0 (even with y_S < 0, singlet sits homogeneously at s=s0_min!)
    p_zp = EFTParams(x=0.25, y=-0.40, y_S=-0.30, x_S=0.25, x_HS=0.0, q=0.0)
    r_zp = solve_sphaleron_cheb(p_zp, v_phi=np.sqrt(0.40/0.25), s_vac=np.sqrt(0.30/0.25)/np.sqrt(0.40/0.25), N=60, R_max=30.0)
    r_min_zp = solve_sphaleron_cheb(EFTParams(x=0.25, y=-0.40, q=0.0), N=60, R_max=30.0)
    print(f"  4a) Zero portal: E_dyn={r_zp.E_tot:.9f}, E_min={r_min_zp.E_tot:.9f}, diff={abs(r_zp.E_tot - r_min_zp.E_tot):.2e}, E_Skin={r_zp.E_Skin:.2e}")
    out["gate4_zero_portal"] = {
        "E_dyn": float(r_zp.E_tot), "E_min": float(r_min_zp.E_tot),
        "abs_diff": float(abs(r_zp.E_tot - r_min_zp.E_tot)), "E_Skin": float(r_zp.E_Skin),
    }

    # 4b) Non-Z2 cubic portal heavy-singlet decoupling: hold x_eff = x - a1^2/(8*y_S) = 0.025, y = y_c(0.025) fixed!
    # Run BOTH x_S = 0.0 (EXACT same V_eff(phi) = min_s V(phi, s) to ALL orders -> pure dynamical gradient lag!)
    # AND x_S = 0.25 (realistic xSM including singlet-quartic dim-8+ shifts!).
    x_eff = 0.025
    y_eff = Q_GAUGE_LO**2 / (2.0 * x_eff)
    r_min_eff = solve_sphaleron_cheb(EFTParams(x=x_eff, y=y_eff, q=Q_GAUGE_LO), N=60, R_max=30.0)
    dec_rows = []
    dx_shift = 0.10  # hold a1^2 / (8*y_S) = 0.10 fixed => x = 0.125!
    for x_S_val in [0.0, 0.25]:
        print(f"  -- x_S = {x_S_val:.2f} --")
        for y_S in [0.2, 0.5, 1.0, 2.0, 5.0, 10.0, 30.0, 100.0, 300.0]:
            a1 = np.sqrt(8.0 * y_S * dx_shift)
            p_d = EFTParams(x=x_eff + dx_shift, y=y_eff, y_S=y_S, x_S=x_S_val, x_HS=0.0, a1=a1, q=Q_GAUGE_LO)
            try:
                r_d = solve_sphaleron_cheb(p_d, N=60, R_max=30.0)
            except ValueError as e:
                print(f"  4b) x_S={x_S_val:.2f} y_S={y_S:5.1f} | skipped ({e})")
                continue
            m_W = 0.5 * r_d.v_phi
            mS_over_mW = np.sqrt(y_S) / m_W
            rel_S = (r_d.S_3D - r_min_eff.S_3D) / r_min_eff.S_3D
            dec_rows.append({
                "x_S": x_S_val, "y_S": y_S, "a1": float(a1), "mS_over_mW": float(mS_over_mW),
                "v_phi": float(r_d.v_phi), "S_3D_dyn": float(r_d.S_3D), "S_3D_min": float(r_min_eff.S_3D),
                "rel_diff_S3D": float(rel_S), "E_Skin": float(r_d.E_Skin), "derrick": float(r_d.derrick_rel),
            })
            print(f"  4b) x_S={x_S_val:.2f} y_S={y_S:5.1f} mS/mW={mS_over_mW:5.2f} | S_3D={r_d.S_3D:.5f} (min {r_min_eff.S_3D:.5f}, d={rel_S:+.3%}) E_Skin={r_d.E_Skin:.2e}")
    out["gate4_decoupling_cubic"] = dec_rows

    # 4c) 1-loop singlet Gelfand-Yaglom determinant decoupling check vs CW/LDA!
    print("\n  4c) Gelfand-Yaglom 1-loop singlet determinant vs CW + grad expansion:")
    p_gy = EFTParams(x=0.025, y=Q_GAUGE_LO**2 / (2.0 * 0.025), q=Q_GAUGE_LO)
    r_gy = solve_sphaleron_cheb(p_gy, N=60, R_max=30.0)
    gy_rows = []
    # Fixed x_HS = 0.8 (alpha_h = x_HS / 2 = 0.4 in xi = 2 m_W r units)
    x_HS_test = 0.8
    for mS0_ratio in [0.1, 0.3, 0.6, 1.0, 2.0, 4.0]:
        mS0_sq = mS0_ratio**2
        alpha_h = 0.5 * x_HS_test
        mS_inf = np.sqrt(mS0_sq + alpha_h)
        det = compute_singlet_det_gelfand_yaglom(r_gy.xi, r_gy.h, mS_inf, mS0_sq, alpha_h, l_max=90, R_max=25.0, n_pts=800)
        gy_rows.append({"mS0_over_2mW": mS0_ratio, "mS_inf_over_2mW": float(mS_inf), **det})
        print(
            f"    mS(0)/(2mW)={mS0_ratio:.2f} | dS1_GY={det['delta_S1_exact']:+.5f} "
            f"| CW={det['delta_S1_CW']:+.5f} | CW+DE2={det['delta_S1_DE2']:+.5f} | ratio GY/CW={det['delta_S1_exact']/det['delta_S1_CW']:.4f}"
        )
    out["gate4_gy_vs_cw"] = gy_rows

    out["scope"] = 'Ancillary data. Rotational factors use the archived convention. For the revised examples and projection see threshold_resolution.json. The HTM trial at rho1 minus rho2 equal to 10 fails the virial test and is retained only as a failed diagnostic.'
    out_path = DATA_DIR / "benchmarks.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved benchmarks to {out_path}")
    return out


if __name__ == "__main__":
    run_all_benchmarks()
