"""Reproducible driver for PC-003818 (Parts A and B).

Usage:
  python3 run_all.py [--partA-only | --partB-only]
Writes results_partA.json and results_partB.json next to this script.
"""

import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import json
import time
import pathlib
import numpy as np
from scipy.integrate import trapezoid

from potentials import (
    get_primary_models, ThinWallQuartic,
)
from coupled_det import (
    solve_bounce_bvp, matrix_gy_l,
    matrix_gy_l_mpmath, fredholm_det_l, finite_ball_fd_det_l, lowest_eigs_fd,
    compute_full_det_3d, compute_naive_adiabatic_approx, matrix_gy_band, gl_panel_nodes, ZETA2_5_2,
)
from path_deform_analysis import run_all_part_a


def init_guess(r, amp, R0=2.0, w=0.9):
    prof = 0.5 * (1.0 - np.tanh((r - R0) / w))
    return prof[:, None] * np.asarray(amp)[None, :]


def run_cw_feynman_check():
    """Compare the d=3 subtracted sum, including -2*I1, with the tadpole
    and bubble for a weak Gaussian perturbation. Integrate the bubble numerically.
    """
    out = []
    for m, amp, R, lmax in [(1.0, 1e-3, 2.0, 80), (2.5, 1e-3, 2.0, 100)]:
        dw_fn = lambda r, a=amp, R_=R: a * np.exp(-(r / R_)**2)
        I1 = 0.5 * amp * R**2
        I2 = 2.0 * m**2 * amp * (0.5 * R**4) + amp**2 * (0.5 * (0.5 * R**2)**2)
        s = 0.0
        waves = matrix_gy_band(0, lmax, np.array([m]), lambda r: np.array([[dw_fn(r)]]),
                               25., 1e-12, 1e-14)
        for l in range(lmax + 1):
            Rl = float(waves[l, 0, 0])
            nu = l + 0.5
            if l <= 1:
                s += (2 * l + 1) * np.log(Rl)
            else:
                s += (2 * l + 1) * (np.log(Rl) - I1 / (2.0 * nu) + I2 / (8.0 * nu**3))
        half_ln = 0.5 * (s - 2.0 * I1 - 0.25 * I2 * ZETA2_5_2)
        # Exact 1-loop tadpole + bubble in d=3:
        tad = -0.5 * m * amp * (R**3) * np.sqrt(np.pi) / 4.0
        ks = np.linspace(1e-6, 12.0 / R, 6000)
        dw_k = amp * (np.sqrt(np.pi) * R)**3 * np.exp(-0.25 * ks**2 * R**2)
        Bk = np.arctan(ks / (2.0 * m)) / (4.0 * np.pi * ks)
        bubble = -0.25 * float(trapezoid(ks**2 * dw_k**2 * Bk / (2.0 * np.pi**2), ks))
        out.append({
            "m": m, "amp": amp, "R": R, "lmax": lmax,
            "GY_half_ln_det": half_ln,
            "exact_tadpole": tad,
            "exact_bubble": bubble,
            "exact_sum": tad + bubble,
            "abs_diff": abs(half_ln - (tad + bubble)),
            "rel_diff": abs(half_ln - (tad + bubble)) / abs(tad + bubble),
            "minus_2I1_sensitivity": abs(I1),
        })
    return out


def run_thin_wall_2202_check():
    """Compare numerical d=3 determinant against Ivanov-Matteini-Nemevsek-Ubaldi
    (arXiv:2202.04498) Eq. (2.2):
      Delta^2 * (1/2) ln|det'/det_FV| -> (20 + 9*ln 3) / 54 = 0.55347242...
    as Delta -> 0+ for V(phi) = (1/8)(phi^2 - 1)^2 + Delta*(phi - 1).
    """
    target = (20.0 + 9.0 * np.log(3.0)) / 54.0
    rows = []
    for Delta in [0.10, 0.08, 0.06]:
        # With s=-phi the potential is (s^2-1)^2/8 - Delta*(s+1).
        pot = ThinWallQuartic(eps_tilt=Delta)
        # Estimate thin-wall radius R_TW = 2*sigma / eps_V: sigma = int_{-1}^1 sqrt(2 V0) ds = 2/3, eps_V = 2*Delta => R_TW = 2/(3*Delta)
        R_tw = 2.0 / (3.0 * Delta)
        rmax = max(25.0, R_tw + 15.0)
        b = solve_bounce_bvp(
            pot, lambda r, R_=R_tw, st=pot.s_t, sf=pot.s_f: init_guess(r, [st - sf], R0=R_, w=1.2),
            rmax=rmax, tol=1e-10, max_nodes=30000, n_init=300,
        )
        # Need higher lmax as R_tw grows (l ~ m*R_tw ~ 1/Delta!)
        lmax = int(max(80, 12.0 * R_tw))
        d = compute_full_det_3d(b, pot, lmax=lmax, rmax=rmax, rtol=1e-10, atol=1e-12)
        val = 0.5 * d["ln_det_abs"] * (Delta**2)
        rows.append({
            "Delta": Delta, "R_tw": R_tw, "S3": b["S3"],
            "S3_tw_leading": (16.0 * np.pi / 3.0) * (2.0 / 3.0)**3 / (2.0 * Delta)**2,
            "virial": b["virial"], "lmax": lmax,
            "ln_det_abs": d["ln_det_abs"],
            "Delta2_half_ln_det": val,
            "analytic_limit": target,
            "rel_err_vs_leading": (val - target) / target,
            "tail_last": d["tail_last"],
        })
        print(f"  [TW] Delta={Delta:.2f} R={R_tw:.2f} lmax={lmax}: Delta^2*0.5*ln|det|={val:.6f} vs {target:.6f} (rel={(val-target)/target:+.4f})", flush=True)
    return rows


def fd_comparison(l, bounce, pot, ref):
    """Finite-ball comparison at R=16 for the moderate-mass benchmarks.

    The reference ratio only enters the final error calculation. For l=1,
    check the small eigenvalue and its gap in the benchmark mass units.
    """
    vals = []
    for nr in [200, 400, 800]:
        v, nb, nf_ = finite_ball_fd_det_l(l, bounce, pot, nr=nr, rmax=16.0)
        row = {"nr": nr, "h": 16.0/(nr+1), "val": v, "n_neg_diff": nb - nf_}
        if l == 1:
            # At finite h the translation has a small nonzero eigenvalue.
            # Remove that particular eigenvalue before extrapolation.
            eig = lowest_eigs_fd(1, bounce, pot, nr=nr, rmax=16.0, k=2)
            if abs(eig[0]) >= 0.01 or eig[1] < 0.5:
                raise RuntimeError("No isolated near-zero finite-difference mode")
            row.update({"raw_ratio": v, "lambda0": float(eig[0]), "lambda1": float(eig[1]),
                        "val": float(v / eig[0])})
        vals.append(row)
    # Richardson using the actual ratio of h=R/(nr+1), before rounding.
    q = (vals[-2]["h"] / vals[-1]["h"])**2
    rich = (q * vals[-1]["val"] - vals[-2]["val"]) / (q - 1.0)
    return {"l": l, "GY_ref": ref, "vals": vals, "richardson": rich,
            "rel_diff": abs(rich - ref) / abs(ref)}


def run_all_part_b():
    models = get_primary_models()
    out = {}

    print("[Part B.1] 3D Feynman tadpole+bubble check...", flush=True)
    out["cw_feynman_check"] = run_cw_feynman_check()

    print("[Part B.2] Thin-wall 2202.04498 benchmark...", flush=True)
    out["thin_wall_2202"] = run_thin_wall_2202_check()

    print("[Part B.3] M6_single, M5_decoupled, M5_rotated (SO(2) invariance)...", flush=True)
    b6 = solve_bounce_bvp(models["M6_single"], lambda r: init_guess(r, [1.8]), rmax=22.0, tol=1e-11)
    b5d = solve_bounce_bvp(models["M5_decoupled"], lambda r: init_guess(r, [1.8, 0.0]), rmax=22.0, tol=1e-11)
    b5r = solve_bounce_bvp(models["M5_rotated"], lambda r: init_guess(r, models["M5_rotated"].R @ np.array([1.8, 0.0])), rmax=22.0, tol=1e-11)
    d6 = compute_full_det_3d(b6, models["M6_single"], lmax=60)
    d5d = compute_full_det_3d(b5d, models["M5_decoupled"], lmax=60)
    d5r = compute_full_det_3d(b5r, models["M5_rotated"], lmax=60)

    def summarize(b, d):
        return {
            "nf": b["nf"], "S3": b["S3"], "virial": b["virial"],
            "rmax": b["rmax"], "lmax": d["terms"][-1]["l"],
            "phi0": b["phi0"].tolist(),
            "coll_coord_factor_T1": float((b["S3"] / (2.0 * np.pi))**1.5),
            "I1": d["I1"], "I2": d["I2"], "comm_max": d["comm_max"],
            "u0_norm2": d["u0_norm2"], "u0_norm2_derrick": d["u0_norm2_derrick"],
            "n_zeros_l0": d["n_zeros_l0"],
            "R0_gy": d["R0_gy"], "R1_raw_gy": d["R1_raw_gy"],
            "R1_prime_gy": d["R1_prime_gy"], "R1_prime_wint": d["R1_prime_wint"],
            "R1_prime_ortho_err": d["R1_prime_ortho_err"],
            "R1_prime_wronsk_err": d["R1_prime_wronsk_err"],
            "wkb2_analytic": d["wkb2_analytic"], "sum_sub": d["sum_sub"],
            "ln_det_abs": d["ln_det_abs"], "D_factor": d["D_factor"],
            "tail_last": d["tail_last"],
        }

    out["M6_single"] = summarize(b6, d6)
    out["M5_decoupled"] = summarize(b5d, d5d)
    out["M5_rotated"] = summarize(b5r, d5r)
    out["M5_rotation_invariance_diff"] = abs(d5r["ln_det_abs"] - d5d["ln_det_abs"])

    # Independent check of M5_decoupled v-sector scalar determinant + M6_single == M5_decoupled!
    m2_v = models["M5_decoupled"].m2
    gp_v = models["M5_decoupled"].g_portal
    def dw_v(r):
        return gp_v * float(b6["sol"].sol(r)[0])**2
    rs_v, ws_v = gl_panel_nodes(0.0, 22.0, n_panels=24, order=24)
    dw_va = gp_v * (b6["sol"].sol(rs_v)[0])**2
    I1_v = float(np.sum(ws_v * rs_v * dw_va))
    I2_v = float(np.sum(ws_v * rs_v**3 * (2.0 * m2_v**2 * dw_va + dw_va**2)))
    sv = 0.0
    waves_v = matrix_gy_band(0, 60, np.array([m2_v]), lambda r: np.array([[dw_v(r)]]),
                             22., 1e-11, 1e-13)
    for l in range(61):
        Rl_v = float(waves_v[l, 0, 0])
        nu = l + 0.5
        if l <= 1: sv += (2 * l + 1) * np.log(Rl_v)
        else: sv += (2 * l + 1) * (np.log(Rl_v) - I1_v / (2.0 * nu) + I2_v / (8.0 * nu**3))
    ln_det_v = sv - 2.0 * I1_v - 0.25 * I2_v * ZETA2_5_2
    out["M5_factorization_check"] = {
        "ln_det_M6_plus_v": d6["ln_det_abs"] + ln_det_v,
        "ln_det_M5_dec": d5d["ln_det_abs"],
        "abs_diff": abs((d6["ln_det_abs"] + ln_det_v) - d5d["ln_det_abs"]),
    }
    print(f"  M5_rot-dec diff={out['M5_rotation_invariance_diff']:.2e}, factoriz diff={out['M5_factorization_check']['abs_diff']:.2e}", flush=True)

    # Primary genuinely non-commuting 2-field bounce: M1_curved
    print("[Part B.4] M1_curved full solve + convergence tables + independent cross-checks...", flush=True)
    pot1 = models["M1_curved"]
    b1 = solve_bounce_bvp(pot1, lambda r: init_guess(r, [1.7, 0.75]), rmax=22.0, tol=1e-11)
    d1_100 = compute_full_det_3d(b1, pot1, lmax=100, rmax=22.0, rtol=1e-11, atol=1e-13)
    out["M1_curved"] = summarize(b1, d1_100)
    out["M1_terms"] = d1_100["terms"]
    print(f"  M1 K=100 log ratio={d1_100['ln_det_abs']:.10f}", flush=True)
    lam_minus_1 = lowest_eigs_fd(0, b1, pot1, nr=400, rmax=16.0, k=3)
    eigs1_1 = lowest_eigs_fd(1, b1, pot1, nr=400, rmax=16.0, k=3)
    out["M1_curved"]["fd_l0_eigs"] = lam_minus_1.tolist()
    out["M1_curved"]["fd_l1_eigs"] = eigs1_1.tolist()
    # Legacy illustrative product at T=1, using an assumed growth frequency.
    # The scalar determinant factor is stored separately as D_factor.
    out["M1_curved"]["A_over_T4_at_T1"] = float(
        (np.sqrt(abs(lam_minus_1[0])) / (2.0 * np.pi))
        * ((b1["S3"] / (2.0 * np.pi))**1.5)
        * d1_100["D_factor"]
    )

    # lmax convergence table (WKB1 vs WKB1+WKB2)
    lmax_table = []
    sum_w1 = 0.0
    sum_w2 = 0.0
    for t in d1_100["terms"]:
        l = t["l"]
        sum_w1 += (2 * l + 1) * (t["logR"] - t["wkb1"])
        sum_w2 += t["rem"]
        if l in (10, 20, 30, 40, 60, 80, 100):
            ln_w1 = np.log(abs(d1_100["R0_gy"])) + 3.0 * np.log(abs(d1_100["R1_prime_gy"])) - 2.0 * d1_100["I1"] + sum_w1
            ln_w2 = np.log(abs(d1_100["R0_gy"])) + 3.0 * np.log(abs(d1_100["R1_prime_gy"])) - 2.0 * d1_100["I1"] + d1_100["wkb2_analytic"] + sum_w2
            lmax_table.append({"lmax": l, "ln_det_WKB1": float(ln_w1), "ln_det_WKB2": float(ln_w2), "rem_l": float(t["rem"])})
    out["M1_lmax_convergence"] = lmax_table

    # rmax convergence table (with bounce re-solved on each rmax!)
    rmax_table = []
    for rm in [12.0, 16.0, 20.0, 24.0, 28.0]:
        br = solve_bounce_bvp(pot1, lambda r: init_guess(r, [1.7, 0.75]), rmax=rm, tol=1e-11)
        dr = compute_full_det_3d(br, pot1, lmax=60, rmax=rm, rtol=1e-11, atol=1e-13)
        rmax_table.append({
            "rmax": rm, "S3": br["S3"], "R0": dr["R0_gy"],
            "R1_prime": dr["R1_prime_gy"], "ln_det_abs": dr["ln_det_abs"], "D_factor": dr["D_factor"],
        })
    out["M1_rmax_convergence"] = rmax_table
    print("  M1 radial sweep done", flush=True)

    # ODE tolerance convergence table
    tol_table = []
    for rtol, atol in [(1e-6, 1e-8), (1e-8, 1e-10), (1e-10, 1e-12), (1e-12, 1e-14)]:
        dt = compute_full_det_3d(b1, pot1, lmax=60, rmax=22.0, rtol=rtol, atol=atol)
        tol_table.append({
            "rtol": rtol, "atol": atol, "R0": dt["R0_gy"],
            "R1_prime": dt["R1_prime_gy"], "ln_det_abs": dt["ln_det_abs"], "D_factor": dt["D_factor"],
        })
    out["M1_tol_convergence"] = tol_table
    print("  M1 tolerance sweep done", flush=True)

    # Independent cross-checks on M1_curved: mpmath (dps=50), Fredholm Richardson, FD Richardson, GY eps-shift
    print("[Part B.5] Independent cross-checks (mpmath, Fredholm, FD, eps-shift)...", flush=True)
    mp_check = []
    for l in [0, 2, 5]:
        r_gy, _, _ = matrix_gy_l(l, b1, pot1, rmax=20.0, rtol=1e-12, atol=1e-14)
        r_mp = matrix_gy_l_mpmath(l, b1, pot1, rmax=20.0, dps=50, n_steps=200)
        mp_check.append({"l": l, "GY_float64": r_gy, "GY_mpmath_dps50": r_mp, "rel_diff": abs(r_gy - r_mp) / abs(r_mp)})
    out["M1_mpmath_check"] = mp_check

    fred_check = []
    for l in [0, 1, 2, 5]:
        vals = []
        for npan, ord_ in [(16, 12), (24, 14), (36, 16)]:
            if l == 1:
                v, l0 = fredholm_det_l(1, b1, pot1, rmax=16.0, n_panels=npan, order=ord_, remove_zero_mode=True)
                vals.append({"M": npan * ord_, "val": v, "lam0": l0})
            else:
                v, neg = fredholm_det_l(l, b1, pot1, rmax=16.0, n_panels=npan, order=ord_)
                vals.append({"M": npan * ord_, "val": v, "neg": neg})
        # O(1/M^2) Richardson extrapolation of last two points
        M1_, v1_ = vals[-2]["M"], vals[-2]["val"]
        M2_, v2_ = vals[-1]["M"], vals[-1]["val"]
        rich = (M2_**2 * v2_ - M1_**2 * v1_) / (M2_**2 - M1_**2)
        ref = d1_100["R1_prime_gy"] if l == 1 else matrix_gy_l(l, b1, pot1, rmax=22.0, rtol=1e-12, atol=1e-14)[0]
        fred_check.append({"l": l, "GY_ref": ref, "vals": vals, "richardson": rich, "rel_diff": abs(rich - ref) / abs(ref)})
    out["M1_fredholm_check"] = fred_check

    fd_check = []
    for l in [0, 1, 2, 5]:
        ref = d1_100["R1_prime_gy"] if l == 1 else matrix_gy_l(
            l, b1, pot1, rmax=22.0, rtol=1e-12, atol=1e-14
        )[0]
        fd_check.append(fd_comparison(l, b1, pot1, ref))
    out["M1_fd_check"] = fd_check
    print(f"  FD primed l=1 R={fd_check[1]['richardson']:.10f}", flush=True)

    eps_check = []
    for eps in [1e-4, 1e-5, 1e-6, 1e-7]:
        r1e, _, _ = matrix_gy_l(1, b1, pot1, rmax=22.0, eps_shift=eps, rtol=1e-12, atol=1e-14)
        eps_check.append({"eps": eps, "R1_over_eps": r1e / eps, "diff_vs_exact_z1": abs(r1e / eps - d1_100["R1_prime_gy"])})
    out["M1_l1_eps_check"] = eps_check

    # Non-commuting WKB I2 verification
    wkb_i2_check = []
    for l in [10, 20, 40, 60, 80, 100]:
        r_l = d1_100["terms"][l - 2]["Rl"]
        nu = l + 0.5
        est = -8.0 * nu**3 * (np.log(r_l) - d1_100["I1"] / (2.0 * nu))
        wkb_i2_check.append({"l": l, "est_I2": float(est), "exact_I2": d1_100["I2"], "rel_err": abs(est - d1_100["I2"]) / abs(d1_100["I2"])})
    out["M1_wkb_I2_check"] = wkb_i2_check

    # Naive adiabatic comparison
    out["M1_naive_adiabatic"] = compute_naive_adiabatic_approx(b1, pot1, lmax=100)
    out["M1_naive_adiabatic"]["exact_ln_l_ge_2"] = d1_100["sum_sub"] + d1_100["wkb2_analytic"]

    # Second non-commuting 2-field bounce: M2_strong_bend
    print("[Part B.6] M2_strong_bend & M4_three_field...", flush=True)
    pot2 = models["M2_strong_bend"]
    b2 = solve_bounce_bvp(pot2, lambda r: init_guess(r, [1.5, -0.5]), rmax=22.0, tol=1e-11)
    d2 = compute_full_det_3d(b2, pot2, lmax=80, rmax=22.0, rtol=1e-11, atol=1e-13)
    out["M2_strong_bend"] = summarize(b2, d2)
    r1e_2, _, _ = matrix_gy_l(1, b2, pot2, rmax=22.0, eps_shift=1e-6, rtol=1e-12, atol=1e-14)
    r0_2_fr, _ = fredholm_det_l(0, b2, pot2, rmax=16.0, n_panels=24, order=14)
    out["M2_strong_bend"]["R0_fred"] = r0_2_fr
    out["M2_strong_bend"]["R1_eps1e-6"] = r1e_2 / 1e-6

    # Genuinely coupled 3-field bounce: M4_three_field (N=3!)
    pot4 = models["M4_three_field"]
    b4 = solve_bounce_bvp(pot4, lambda r: init_guess(r, [1.7, 0.7, 0.3]), rmax=22.0, tol=1e-11)
    d4 = compute_full_det_3d(b4, pot4, lmax=80, rmax=22.0, rtol=1e-11, atol=1e-13)
    out["M4_three_field"] = summarize(b4, d4)
    out["M4_group_check"] = []
    for l in (2, 80):
        single = matrix_gy_l(l, b4, pot4, rmax=22., rtol=1e-11, atol=1e-13)[0]
        grouped = d4["terms"][l-2]["Rl"]
        out["M4_group_check"].append({"l": l, "grouped": grouped, "single": single,
                                     "relative_difference": abs(grouped / single - 1)})
    r1e_4, _, _ = matrix_gy_l(1, b4, pot4, rmax=22.0, eps_shift=1e-6, rtol=1e-12, atol=1e-14)
    r0_4_fr, _ = fredholm_det_l(0, b4, pot4, rmax=16.0, n_panels=20, order=12)
    out["M4_three_field"]["R0_fred"] = r0_4_fr
    out["M4_three_field"]["R1_eps1e-6"] = r1e_4 / 1e-6

    return out


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parts = parser.add_mutually_exclusive_group()
    parts.add_argument("--partA-only", action="store_true")
    parts.add_argument("--partB-only", action="store_true")
    args = parser.parse_args()
    t0 = time.time()
    out_dir = pathlib.Path(__file__).resolve().parent
    if not args.partB_only:
        print("=== Running Part A ===", flush=True)
        res_a = run_all_part_a()
        (out_dir / "results_partA.json").write_text(json.dumps(res_a, indent=2, allow_nan=False) + "\n")
        print(f"=== Part A done in {time.time() - t0:.1f}s ===", flush=True)

    if args.partA_only:
        return
    t1 = time.time()
    print("=== Running Part B ===", flush=True)
    res_b = run_all_part_b()
    (out_dir / "results_partB.json").write_text(json.dumps(res_b, indent=2, allow_nan=False) + "\n")
    print(f"=== Part B done in {time.time() - t1:.1f}s (total {time.time() - t0:.1f}s) ===", flush=True)


if __name__ == "__main__":
    main()
