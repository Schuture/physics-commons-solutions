"""Mandatory Gate #1 & #2 verification suite:
1. Exact zero-mode and negative-mode checks (multiplicity 6, 1 negative mode).
2. Per-K tadpole sum check vs exact analytic formula.
3. Convergence in K_base, nu_max, n_nu, R_max at xi = 0.4 and xi = 1.0.
4. Full 7-point reproduction of Baacke & Junker (hep-th/9402078) Table 1.
5. Zero-mode factor check vs Carson-McLerran / 2506.01585 at x = 0.29 (xi = 1.5232).
"""

from __future__ import annotations

import json
from pathlib import Path
import time
import numpy as np
from scipy.integrate import simpson

from bj_potentials import tree_potential, scalar_fluct_potentials
from sphaleron_solver import solve_sphaleron
from compute_det import (
    check_zero_and_negative_modes,
    compute_F_tad_K,
    compute_det,
    compute_zero_modes,
)

BJ94_TABLE1 = {
    0.4: {"lam_g2": 0.020, "w_minus": 1.32, "ln_k_tilde": 2.02, "ln_k": -46.80, "phi3": -45.23},
    0.5: {"lam_g2": 0.031, "w_minus": 1.36, "ln_k_tilde": 1.73, "ln_k": -31.00, "phi3": -29.43},
    0.6: {"lam_g2": 0.045, "w_minus": 1.39, "ln_k_tilde": 1.52, "ln_k": -22.30, "phi3": -20.68},
    0.8: {"lam_g2": 0.080, "w_minus": 1.45, "ln_k_tilde": 1.34, "ln_k": -13.64, "phi3": -11.87},
    1.0: {"lam_g2": 0.125, "w_minus": 1.51, "ln_k_tilde": 1.32, "ln_k": -9.64, "phi3": -7.73},
    1.5: {"lam_g2": 0.281, "w_minus": 1.62, "ln_k_tilde": 1.46, "ln_k": -5.96, "phi3": -3.57},
    2.0: {"lam_g2": 0.500, "w_minus": 1.71, "ln_k_tilde": 1.55, "ln_k": -5.14, "phi3": -2.08},
}


def main():
    t0 = time.time()
    out = {}

    # 1. Per-K tadpole sum check at xi=1.0, nu=1.0 and nu=4.0
    bg1 = solve_sphaleron(tree_potential(1.0), R_max=25.0)
    rb = bg1.r_grid[1:]
    Hb = bg1.H[1:]
    dVGb = np.array([scalar_fluct_potentials(float(hv), bg1.pot)[0] for hv in Hb])
    dVHb = np.array([scalar_fluct_potentials(float(hv), bg1.pot)[1] for hv in Hb])
    I_cW = float(simpson(rb * rb * (6.0 * (Hb * Hb - 1.0) + 3.0 * (dVGb + Hb * Hb - 1.0)), x=rb))
    I_cH = float(simpson(rb * rb * dVHb, x=rb))
    print("=== [1] Per-K tadpole sum vs exact analytic (xi=1.0, 4D static) ===")
    tad_checks = []
    for nu in [0.5, 1.0, 2.5]:
        Km = 80
        tk = compute_F_tad_K(rb, Hb, dVGb, dVHb, bg1.pot.m_H_sq, nu, Km, -1.0)
        s_tk = float(np.sum(tk))
        exact = -0.5 * (I_cW / np.sqrt(1.0 + nu * nu) + I_cH / np.sqrt(bg1.pot.m_H_sq + nu * nu))
        rel = abs(s_tk - exact) / abs(exact)
        print(f"  nu={nu:.1f} (Km={Km}): sum_K={s_tk:+.6f}, exact={exact:+.6f}, rel_diff={rel:.2e}")
        tad_checks.append({"nu": nu, "K_max": Km, "sum_K": s_tk, "exact": exact, "rel_diff": rel})
    out["tadpole_sum_check"] = tad_checks

    # 2. Spectral check at xi=1.0 (6 zero modes, 1 negative mode)
    print("\n=== [2] Zero & negative mode spectral check (xi=1.0) ===")
    spec = check_zero_and_negative_modes(bg1)
    print(" ", {k: v for k, v in spec.items() if not k.endswith("_vals")})
    assert spec["M0_sign"] == -1 and spec["M0_flips"] == 1
    assert spec["E0_flips"] == 0 and spec["FP0_flips"] == 0 and spec["FP1_flips"] == 0 and spec["M2_flips"] == 0
    assert spec["M1_zm_drift"] < 3e-4 and spec["E1_zm_drift"] < 3e-4
    out["spectral_check_xi1"] = spec

    # 3. Convergence table at xi=1.0 (K_base, nu_max, n_nu, R_max)
    print("\n=== [3] Convergence table at xi=1.0 (4D static, ln_k_tilde in gv units) ===")
    conv_xi1 = []
    configs = [
        ("K_base=25, nm=6.5, n=18, R=25", dict(K_base=25, K_slope=7.0, nu_max=6.5, n_nu=18), 25.0),
        ("K_base=40, nm=6.5, n=20, R=25", dict(K_base=40, K_slope=9.0, nu_max=6.5, n_nu=20), 25.0),
        ("K_base=55, nm=6.5, n=20, R=25", dict(K_base=55, K_slope=11.0, nu_max=6.5, n_nu=20), 25.0),
        ("K_base=40, nm=9.0, n=22, R=25", dict(K_base=40, K_slope=9.0, nu_max=9.0, n_nu=22), 25.0),
        ("K_base=40, nm=13.0, n=26, R=25", dict(K_base=40, K_slope=9.0, nu_max=13.0, n_nu=26), 25.0),
        ("K_base=40, nm=6.5, n=28, R=25", dict(K_base=40, K_slope=9.0, nu_max=6.5, n_nu=28), 25.0),
        ("K_base=40, nm=6.5, n=20, R=35", dict(K_base=40, K_slope=9.0, nu_max=6.5, n_nu=20), 35.0),
    ]
    bg1_35 = solve_sphaleron(tree_potential(1.0), R_max=35.0)
    for label, kw, Rm in configs:
        bg_u = bg1 if Rm == 25.0 else bg1_35
        r = compute_det(bg_u, fp_weight=-1.0, **kw)
        print(f"  {label}: ln_k~={r['ln_k_tilde_gv']:+.5f}, ln_k={r['ln_k_full_gv']:+.5f}, C3={r['C3']:+.3f}, I_hi={r['I_hi_Fren']:+.4f}, max_tail={r['max_abs_K_tail']:.5f}")
        conv_xi1.append({"label": label, "ln_k_tilde_gv": r["ln_k_tilde_gv"], "ln_k_full_gv": r["ln_k_full_gv"], "C3": r["C3"], "I_hi": r["I_hi_Fren"], "max_tail": r["max_abs_K_tail"]})
    out["convergence_xi1"] = conv_xi1

    # 4. Full 7-point Gate #1 table vs hep-th/9402078 Table 1
    print("\n=== [4] Full hep-th/9402078 Table 1 reproduction (K_base=40, K_slope=9, nu_max=6.5, n_nu=20) ===")
    print(f"{'xi':>4s} {'l/g2':>6s} | {'w-':>6s} {'(BJ)':>5s} | {'ln k~':>7s} {'(BJ)':>6s} {'diff':>6s} | {'ln k':>7s} {'(BJ)':>7s} {'diff':>6s} | {'Phi3':>7s} {'(BJ)':>7s} | {'lnZm':>6s}")
    rows = []
    prev_bg = None
    for xi in [0.4, 0.5, 0.6, 0.8, 1.0, 1.5, 2.0]:
        R_max = max(25.0, 14.0 / xi)
        init_sol = (prev_bg.r_grid[1:], np.vstack([prev_bg.f[1:], prev_bg.fp[1:], prev_bg.H[1:], prev_bg.Hp[1:]])) if prev_bg else None
        bg = solve_sphaleron(tree_potential(xi), R_max=R_max, init_sol=init_sol, tol=1e-9, max_nodes=30000)
        prev_bg = bg
        zm = compute_zero_modes(bg)
        det = compute_det(bg, fp_weight=-1.0, K_base=40, K_slope=9.0, nu_max=6.5, n_nu=20)
        ref = BJ94_TABLE1[xi]
        print(
            f"{xi:4.1f} {xi*xi/8:6.3f} | {det['w_minus']:6.3f} {ref['w_minus']:5.2f} | "
            f"{det['ln_k_tilde_gv']:+7.3f} {ref['ln_k_tilde']:+6.2f} {det['ln_k_tilde_gv']-ref['ln_k_tilde']:+6.3f} | "
            f"{det['ln_k_full_gv']:+7.2f} {ref['ln_k']:+7.2f} {det['ln_k_full_gv']-ref['ln_k']:+6.2f} | "
            f"{det['phi3_est']:+7.2f} {ref['phi3']:+7.2f} | {zm['ln_zero_prod']:+6.3f}"
        )
        rows.append({
            "xi": xi,
            "lam_g2": xi * xi / 8.0,
            "S_tot": bg.S_tot,
            "virial_err": bg.virial_err,
            "w_minus": det["w_minus"],
            "w_minus_BJ": ref["w_minus"],
            "ln_k_tilde_MW": det["ln_k_tilde_MW"],
            "ln_k_tilde_gv": det["ln_k_tilde_gv"],
            "ln_k_tilde_BJ": ref["ln_k_tilde"],
            "tad_rest": det["tad_rest"],
            "ln_k_full_gv": det["ln_k_full_gv"],
            "ln_k_full_BJ": ref["ln_k"],
            "phi3": det["phi3_est"],
            "phi3_BJ": ref["phi3"],
            "C3": det["C3"],
            "max_abs_K_tail": det["max_abs_K_tail"],
            "zero_modes": zm,
        })
    out["bj94_table1"] = rows

    # 5. SM crossover zero-mode check at x = 0.29 (xi = sqrt(8*0.29) = 1.52315)
    xi_sm = float(np.sqrt(8.0 * 0.29))
    bg_sm = solve_sphaleron(tree_potential(xi_sm), R_max=25.0, init_sol=(prev_bg.r_grid[1:], np.vstack([prev_bg.f[1:], prev_bg.fp[1:], prev_bg.H[1:], prev_bg.Hp[1:]])))
    zm_sm = compute_zero_modes(bg_sm)
    det_sm_3d = compute_det(bg_sm, fp_weight=-2.0, K_base=40, K_slope=9.0, nu_max=6.5, n_nu=20)
    print(f"\n=== [5] SM crossover x=0.29 (xi={xi_sm:.4f}) ===")
    print(f"  Zero modes ln(N_tr*(NV)_rot) = {zm_sm['ln_zero_prod']:.4f}  (2506.01585 / Carson:1989rf: 8.813)")
    print(f"  omega_- (M_W units) = {det_sm_3d['w_minus']:.4f}, (g*v units) = {0.5*det_sm_3d['w_minus']:.4f}  (Carson:1989rf: 2*pi*exp(-2.05) = {2*np.pi*np.exp(-2.05):.4f})")
    print(f"  3D EFT (fp_weight=-2): ln_k~_gv = {det_sm_3d['ln_k_tilde_gv']:+.4f}, tad_rest = {det_sm_3d['tad_rest']:+.4f}, ln_k_full_gv = {det_sm_3d['ln_k_full_gv']:+.4f}, phi3_3d = {det_sm_3d['phi3_est']:+.4f}")
    out["sm_crossover_x029"] = {"xi": xi_sm, "S_tot": bg_sm.S_tot, "zero_modes": zm_sm, "det_3d": {k: v for k, v in det_sm_3d.items() if k not in ("nu_grid", "F_ren", "F_reg", "K_tails", "K_used")}}

    out_path = Path("submission/PC-011328/gate_bj94.json")
    out_path.write_text(json.dumps(out, indent=2))
    print(f"\nSaved {out_path} in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
