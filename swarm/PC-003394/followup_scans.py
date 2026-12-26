"""Ancillary checks on the one-step determinant, triplet and zero modes.

For the corrected F2 data and W=1 searches run run_revision.py.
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
from scipy.linalg import eigh
from scipy.optimize import brentq

from sphaleron_3d import (
    EFTParams,
    Q_GAUGE_LO,
    solve_sphaleron_cheb,
    analyze_stability_and_zero_modes,
    compute_singlet_det_gelfand_yaglom,
    solve_htm_minimal_cheb,
    solve_real_triplet_3d,
)
from bounce_3d import solve_bounce_2field, find_yn_minimal_lo

DATA_DIR = Path(__file__).resolve().parent / "data"


def followup_3_gy_matched() -> dict:
    print("\n=== FOLLOWUP 3: Fixed Study 3 (GY Determinant Matched R_max=45.0) ===")
    x_eff = 0.025
    y_n = find_yn_minimal_lo(x_eff, 137.0, True)
    # Solve background on R_max = 45.0 so Higgs tail e^{-m_h R_max} = e^{-10} < 5e-5!
    r_bg = solve_sphaleron_cheb(EFTParams(x=x_eff, y=y_n, q=Q_GAUGE_LO), N=70, R_max=45.0)
    xi_eval = np.linspace(1e-4, 45.0, 900)
    h_eval = np.interp(xi_eval, r_bg.xi, r_bg.h)
    rows = []
    for x_HS in [0.5, 1.0, 2.0]:
        alpha_h = 0.5 * x_HS
        for m0_rat in [0.05, 0.15, 0.30, 0.50, 0.80, 1.20, 2.00, 3.50, 6.00]:
            m0_sq = m0_rat**2
            m_inf = np.sqrt(m0_sq + alpha_h)
            det = compute_singlet_det_gelfand_yaglom(r_bg.xi, r_bg.h, m_inf, m0_sq, alpha_h, l_max=100, R_max=45.0, n_pts=900)
            # Compute dS_match on the EXACT SAME xi_eval grid [1e-4, 45.0]!
            dS_match = -(1.0 / 3.0) * float(simpson(
                (xi_eval**2) * (1.5 * m0_rat * alpha_h * (h_eval**2 - 1.0) + 0.375 * (alpha_h**2 / m0_rat) * (h_eval**4 - 1.0)),
                x=xi_eval,
            ))
            dS_mass_only = -0.5 * m0_rat * alpha_h * float(simpson((xi_eval**2) * (h_eval**2 - 1.0), x=xi_eval))
            # Also exact dim-6 term -(1/3)*(-1/16)*(alpha_h^3/m0^3)*int xi^2 (h^6 - 1) for analytical check!
            dS_dim6_pred = (1.0 / 48.0) * (alpha_h**3 / m0_rat**3) * float(simpson((xi_eval**2) * (h_eval**6 - 1.0), x=xi_eval))
            dS_rem = det["delta_S1_exact"] - dS_match
            dS_cw_rem = det["delta_S1_CW"] - dS_match
            # Compute the pure-non-analytic shift vs CW+DE2 too!
            row = {
                "x_HS": x_HS, "mS0_over_2mW": m0_rat, "mS_inf_over_2mW": float(m_inf),
                "dS1_GY": det["delta_S1_exact"], "dS1_CW": det["delta_S1_CW"], "dS1_DE2": det["delta_S1_DE2"],
                "dS1_match": dS_match, "dS1_rem_vs_minEFT": float(dS_rem),
                "dS1_cw_rem": float(dS_cw_rem), "dS1_dim6_pred": float(dS_dim6_pred),
                "dS1_GY_minus_CW": float(det["delta_S1_exact"] - det["delta_S1_CW"]),
                "dS1_non_mass_GY": float(det["delta_S1_exact"] - dS_mass_only),
                "dS1_non_mass_quartic_EFT": float(dS_match - dS_mass_only),
            }
            rows.append(row)
            if x_HS == 1.0 or m0_rat in (0.05, 0.30, 1.20, 3.50, 6.00):
                print(
                    f"  x_HS={x_HS:.1f} m0/2mW={m0_rat:4.2f} | GY={det['delta_S1_exact']:+7.3f} match={dS_match:+7.3f} "
                    f"| rem={dS_rem:+8.4f} (dim6={dS_dim6_pred:+8.4f}) | GY-CW={det['delta_S1_exact']-det['delta_S1_CW']:+.4f}"
                )

    # Also test exact 1-loop singlet effective shift on x_eff=0.025 vs 2506.04939 (delta lambda_3 = -a2^2/(32*pi*mu_S)):
    # Check ratio of exact (GY - dS_mass_only) to integrated-out quartic shift (dS_match - dS_mass_only)
    print("  -- Exact non-mass singlet action vs integrated-out quartic EFT (x_HS=1.0) --")
    for r in rows:
        if r["x_HS"] == 1.0:
            ratio = r["dS1_non_mass_GY"] / r["dS1_non_mass_quartic_EFT"]
            print(f"    m0/2mW={r['mS0_over_2mW']:4.2f} | GY_nm={r['dS1_non_mass_GY']:+7.3f} vs EFT_quartic={r['dS1_non_mass_quartic_EFT']:+8.3f} | ratio={ratio:.4f}")
    return {"x_eff": x_eff, "y_n": float(y_n), "R_max": 45.0, "rows": rows}


def followup_4_triplet_eigenvalue() -> dict:
    print("\n=== FOLLOWUP 4: Real SU(2) Triplet (Y=0, J=1) Shell-Mode Eigenvalue ===")
    x, y = 0.30, -1.0
    vp2 = -y / x
    r_ref = solve_sphaleron_cheb(EFTParams(x=x, y=y, q=0.0), N=60, R_max=30.0)
    # Build symmetric radial operator O_Sig = -nabla^2 + (8/3)*(1-f)^2 / r^2 + y_Sig/vp2 + 0.5*x_HS*h^2
    # vs singlet operator O_S = -nabla^2 + y_S/vp2 + 0.5*x_HS*h^2!
    n_fd, R_fd = 240, 20.0
    dr = R_fd / n_fd
    r = (np.arange(n_fd) + 0.5) * dr
    r_half = np.arange(n_fd + 1) * dr
    f = np.interp(r, r_ref.xi, r_ref.f)
    h = np.interp(r, r_ref.xi, r_ref.h)
    c_ang = 8.0 / 3.0

    def lowest_eig(yS_val: float, xHS_val: float, is_triplet: bool) -> float:
        H = np.zeros((n_fd, n_fd))
        M = (r**2) * dr
        for k in range(n_fd):
            if k > 0:
                cL = (r_half[k] ** 2) / dr
                H[k, k] += cL; H[k, k - 1] -= cL
            elif is_triplet:
                H[k, k] += 2.0 * (r_half[0] ** 2) / dr
            if k < n_fd - 1:
                cR = (r_half[k + 1] ** 2) / dr
                H[k, k] += cR; H[k, k + 1] -= cR
            else:
                H[k, k] += 2.0 * (r_half[n_fd] ** 2) / dr
        vss = (yS_val + 0.5 * xHS_val * vp2 * (h**2)) / vp2
        ang = (2.0 * c_ang * (1.0 - f) ** 2) if is_triplet else np.zeros_like(r)
        H[np.arange(n_fd), np.arange(n_fd)] += (ang + (r**2) * vss) * dr
        inv_sq = 1.0 / np.sqrt(M)
        H_sym = (H * inv_sq[:, None]) * inv_sq[None, :]
        return float(eigh(H_sym, eigvals_only=True)[0])

    rows = []
    for x_Sig in [2.0, 5.0, 12.0, 25.0, 50.0, 100.0]:
        y_Sig = -0.97 * np.sqrt(x_Sig / x) * abs(y)
        x_HS = 1.05 * 2.0 * np.sqrt(x * x_Sig)
        e_trip = lowest_eig(y_Sig, x_HS, True)
        e_sing = lowest_eig(y_Sig, x_HS, False)
        row = {"x_Sig": x_Sig, "x_HS": float(x_HS), "eig_triplet": e_trip, "eig_singlet": e_sing}
        if e_trip < 0:
            rt = solve_real_triplet_3d(x=x, y=y, y_Sig=y_Sig, x_Sig=x_Sig, x_HS=x_HS, q=0.0, N=60, R_max=30.0)
            row["s_max_triplet"] = rt["s_max"]
            row["dE_triplet"] = float((rt["E_tot"] - r_ref.E_tot) / r_ref.E_tot)
        rows.append(row)
        print(f"  x_Sig={x_Sig:5.1f} x_HS={x_HS:5.2f} | eig_singlet={e_sing:+.4f} | eig_triplet={e_trip:+.4f}"
              + (f" | s_max={row['s_max_triplet']:.3f} dE={row['dE_triplet']:+.3%}" if e_trip < 0 else ""))
    return {"rows": rows}


def followup_htm_and_zm() -> dict:
    print("\n=== FOLLOWUP 5: HTM rho1=10.0 check, SM rho1=0 R=30, & Zero-Mode Audit ===")
    # Check SM rho1=0 at R_max=30 (matching 2307.04713) vs R_max=inf (Klinkhamer-Manton 1.520)
    r_sm0_30 = solve_sphaleron_cheb(EFTParams(x=0.0, y=0.0, q=0.0), v_phi=1.0, s_vac=0.0, N=60, R_max=30.0, mapping="linear")
    r_sm0_60 = solve_sphaleron_cheb(EFTParams(x=0.0, y=0.0, q=0.0), v_phi=1.0, s_vac=0.0, N=80, R_max=60.0, mapping="linear")
    r_sm0_inf = solve_sphaleron_cheb(EFTParams(x=0.0, y=0.0, q=0.0), v_phi=1.0, s_vac=0.0, N=80, mapping="algebraic", map_L=4.0)
    print(f"  SM rho1=0: R=30 -> {r_sm0_30.E_tot:.5f} (2307.04713: 1.5395) | R=60 -> {r_sm0_60.E_tot:.5f} | inf -> {r_sm0_inf.E_tot:.5f} (KM84: 1.520)")

    # HTM rho1=10.0 with smaller R_max=15 and N=60 (sharp Higgs core!)
    r_h10 = solve_htm_minimal_cheb(rho1=10.05, rho2=0.05, rho3=1e-3, N=60, R_max=15.0)
    print(f"  HTM rho1=10 (R=15, N=60): E={r_h10['E_tot']:.5f} (2307.04713: 2.3639, err={abs(r_h10['E_tot']-2.3639)/2.3639:.2e}, D={r_h10['derrick_rel']:.1e})")
    r_hlg = solve_htm_minimal_cheb(rho1=0.306, rho2=0.1, rho3=100.0, N=80, R_max=120.0)
    print(f"  HTM rho3=100 (R=120, N=80): E={r_hlg['E_tot']:.5f} (2307.04713: ≈1.32, D={r_hlg['derrick_rel']:.1e})")

    # Zero-mode audit at x=0.29 and x=0.025 (also check non-Z2 Study 2 y_S=100, 300 with xS=0.25!)
    r029 = analyze_stability_and_zero_modes(solve_sphaleron_cheb(EFTParams(x=0.29, y=-0.29, q=0.0), v_phi=1.0, s_vac=0.0, N=60, R_max=30.0))
    zm_vphi = (r029.N_tr_vphi**3) * (8.0 * np.pi**2) * (r029.N_rot_vphi**3)
    print(f"  ZM x=0.29: N_tr_vphi={r029.N_tr_vphi:.4f} (N_tr^3={r029.N_tr_vphi**3:.3f}), N_rot_vphi={r029.N_rot_vphi:.4f} ((NV)_rot={8*np.pi**2*r029.N_rot_vphi**3:.1f})")
    print(f"             ln(ZM_vphi)={np.log(zm_vphi):.3f} | ln(ZM_v3=8*ZM_vphi)={np.log(8*zm_vphi):.3f} | ln(ZM_vphi/2)={np.log(0.5*zm_vphi):.3f} (2506.01585: 8.813, 2508.09989: 11.83)")
    # Note: also check exact Study 2 weak-BNPC shift (eta_y=5.75, T_bar=140 GeV) in x_S=0.00!
    return {
        "sm0_R30": r_sm0_30.E_tot, "sm0_R60": r_sm0_60.E_tot, "sm0_inf": r_sm0_inf.E_tot,
        "htm_rho1_10": r_h10, "htm_rho3_100": r_hlg,
        "zm_x029": {
            "N_tr_vphi": r029.N_tr_vphi, "N_rot_vphi": r029.N_rot_vphi,
            "Ntr3_vphi": float(r029.N_tr_vphi**3), "NVrot_vphi": float(8 * np.pi**2 * r029.N_rot_vphi**3),
            "ln_zm_vphi": float(np.log(zm_vphi)), "ln_zm_v3": float(np.log(8 * zm_vphi)),
            "ln_zm_vphi_div2": float(np.log(0.5 * zm_vphi)),
        },
    }


def main():
    out = {}
    out["followup_3_gy_matched"] = followup_3_gy_matched()
    out["followup_4_triplet_eigenvalue"] = followup_4_triplet_eigenvalue()
    out["followup_htm_and_zm"] = followup_htm_and_zm()
    out_path = DATA_DIR / "followup_scans.json"
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nSaved followups to {out_path}")


if __name__ == "__main__":
    main()
