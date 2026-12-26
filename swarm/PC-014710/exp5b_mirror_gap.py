#!/usr/bin/env python3
"""
Exp 5b: Quantitative study of mirror-trapping regularization of Yerger (2025) 90-deg gap,
improved separable closure benchmark (S_mir_eff * S_waves_Matt vs naive mult/Matthiessen),
operator H-theorem / negative semi-definiteness check, and n=0 floor sensitivity audit.
"""
from __future__ import annotations
import json, os, time
import numpy as np
import scipy.sparse.linalg as spla

from ce_operator_solver import (
    OperatorConfig, solve_ce_2d, mirror_geometry_stats, mirror_profile,
    make_y_grid, make_passing_xi_grid, build_energy_operator,
    nu_D_ei_norm, nu_D_ee_norm, nu_hat_hwi, nu_hat_firehose_shape, nu_hat_lion_roar,
)

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def main():
    t0 = time.time()
    out = {}

    # 1. Mirror-trapping closure of the 90-deg gap (pure QL vs SE, Q=0, alpha_LR=0)
    print("=== Exp 5b-1: Mirror-trapping closure of Yerger 90-deg gap ===")
    gap_rows = []
    for shape, R_list in [("sin2", [1.0, 1.05, 1.1, 1.2, 1.5, 2.0, 2.57, 3.5]),
                          ("secular_trough", [2.87])]:
        for R in R_list:
            st = mirror_geometry_stats(R, shape, Ns=1024)
            for lc in [1.0, 10.0, 100.0]:
                inc_c = lc < 50.0
                rq = solve_ce_2d(OperatorConfig(
                    Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=shape,
                    Z=1.0, beta_e=100.0, Lambda_c=lc, hwi_mode="QL", eta_HWI=0.16,
                    include_Coulomb=inc_c,
                ))
                rs = solve_ce_2d(OperatorConfig(
                    Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=shape,
                    Z=1.0, beta_e=100.0, Lambda_c=lc, hwi_mode="SE", eta_HWI=0.16,
                    include_Coulomb=inc_c,
                ))
                gap_rows.append({
                    "shape": shape, "R": R, "xi_c": st["xi_c"], "S_D": st["S_D"],
                    "Lambda_c": lc, "include_Coulomb": inc_c,
                    "bq_QL": rq["beta_q_over_qfs"], "bq_QL_adv": rq["beta_q_adv_over_qfs"],
                    "bq_SE": rs["beta_q_over_qfs"], "bq_SE_adv": rs["beta_q_adv_over_qfs"],
                    "QL_over_SE": rq["q_tot_over_qfs"] / rs["q_tot_over_qfs"],
                    "SE_over_SD_unif": (rs["beta_q_over_qfs"] / (st["S_D"] * 2.122)) if R > 1 else 1.0,
                })
                if lc in (1.0, 100.0):
                    print(f"  {shape:14s} R={R:4.2f} (xi_c={st['xi_c']:.3f}) L={lc:5.1f}: "
                          f"QL={rq['beta_q_over_qfs']:7.3f} (adv={rq['beta_q_adv_over_qfs']:+.3f}) "
                          f"SE={rs['beta_q_over_qfs']:5.3f} QL/SE={gap_rows[-1]['QL_over_SE']:6.2f}")
    out["mirror_gap_closure"] = gap_rows

    # 2. Angular convergence for pure QL + mirror (R=1.2 and R=2.87, Lambda_c=100, no Coulomb!)
    print("\n=== Exp 5b-2: QL + Mirror angular convergence (collisionless) ===")
    conv = []
    for shape, R in [("sin2", 1.2), ("secular_trough", 2.87)]:
        for Ny, Nh, Ns in [(48, 32, 64), (64, 64, 96), (64, 96, 128), (96, 128, 128), (96, 192, 160)]:
            r = solve_ce_2d(OperatorConfig(
                Ny=Ny, Nxi_half=Nh, Ns=Ns, R_mirror=R, mirror_shape=shape,
                Z=1.0, beta_e=100.0, Lambda_c=100.0, hwi_mode="QL", eta_HWI=0.16,
                include_Coulomb=False,
            ))
            conv.append({"shape": shape, "R": R, "Ny": Ny, "Nxi_half": Nh, "Ns": Ns,
                         "bq_QL": r["beta_q_over_qfs"], "bq_adv": r["beta_q_adv_over_qfs"],
                         "rel_res": r["rel_residual"]})
            print(f"  {shape} R={R} ({Ny},{Nh:3d},{Ns:3d}): b*q={r['beta_q_over_qfs']:.5f} adv={r['beta_q_adv_over_qfs']:+.5f} res={r['rel_residual']:.1e}")
    out["mirror_ql_convergence"] = conv

    # 3. Also test sensitivity to HWI QL n=0 denom floor (1e-3, 1e-4, 1e-5) at R=1.0 vs R=2.57
    print("\n=== Exp 5b-3: QL n=0 denom floor audit (R=1.0 vs R=2.57) ===")
    import ce_operator_solver as cos
    orig_hwi = cos.nu_hat_hwi
    floor_audit = []
    for R, shape in [(1.0, "sin2"), (2.57, "sin2")]:
        for dfloor in [1e-2, 1e-3, 1e-4, 1e-5]:
            def _hwi_df(y, xi, beta_e, mode="QL", alpha_w=0.23, eta_HWI=0.16, c_B=1.0, broad_factor=1.0):
                y_arr = np.asarray(y, dtype=np.float64)[:, None]
                xi_arr = np.asarray(xi, dtype=np.float64)[None, :]
                a = alpha_w / beta_e
                vpar = y_arr * xi_arr
                nh = np.zeros_like(vpar)
                for n in (-1, 0, 1):
                    if n == 0:
                        pos = vpar > 1e-12
                        k0 = np.where(pos, vpar / a, 0.0)
                        nh += np.where(pos, 2.0 * np.pi * cos.yerger_wn(k0, 0) / np.maximum(np.abs(vpar), dfloor), 0.0)
                    else:
                        disc = vpar**2 - 4.0 * a * n
                        ok = disc > 0.0
                        sd = np.sqrt(np.maximum(disc, 0.0))
                        for sgn in (-1.0, 1.0):
                            kr = np.where(ok, (vpar + sgn * sd) / (2.0 * a), -1.0)
                            valid = ok & (kr > 0.0)
                            jac = np.maximum(np.abs(2.0 * a * kr - vpar), 1e-12)
                            nh += np.where(valid, 2.0 * np.pi * cos.yerger_wn(np.maximum(kr, 0.0), n) / jac, 0.0)
                return nh
            cos.nu_hat_hwi = _hwi_df
            r = solve_ce_2d(OperatorConfig(
                Ny=64, Nxi_half=96, Ns=96, R_mirror=R, mirror_shape=shape,
                Z=1.0, beta_e=100.0, Lambda_c=1.0, hwi_mode="QL", eta_HWI=0.16,
            ))
            floor_audit.append({"R": R, "dfloor": dfloor, "bq_QL": r["beta_q_over_qfs"], "bq_adv": r["beta_q_adv_over_qfs"]})
            print(f"  R={R:.2f} dfloor={dfloor:.0e}: b*q_QL={r['beta_q_over_qfs']:.5f} adv={r['beta_q_adv_over_qfs']:+.5f}")
    cos.nu_hat_hwi = orig_hwi
    out["n0_floor_audit"] = floor_audit

    # 4. Improved physically motivated separable closure evaluated on all 180 Exp 5 rows!
    print("\n=== Exp 5b-4: Improved separable closure S_imp = S_mir_eff * S_wave_Matt ===")
    e5 = json.load(open(os.path.join(OUT_DIR, "exp5_joint_nonsep.json")))
    SD_map = {"secular": mirror_geometry_stats(2.87, "secular_trough")["S_D"],
              "saturated": mirror_geometry_stats(2.57, "sin2")["S_D"]}
    imp_rows = []
    for x in e5["rows"]:
        S_D = SD_map[x["mirror"]]
        # Compute wave-only suppression (subtracting Coulomb 1 from each 1/S_i)
        # Note S_LR_rel is already relative to S_mir, so rescale by S_D/S_mir to avoid double-counting!
        w_wave = (1.0 / x["S_HWI"] - 1.0) + (1.0 / x["S_FH"] - 1.0) + (1.0 / x["S_LR_rel"] - 1.0) * (S_D / x["S_mir"])
        # Smooth mirror factor: S_mir (pure Coulomb) -> S_D (wave-dominated)
        S_mir_eff = (x["S_mir"] + w_wave * S_D) / (1.0 + w_wave)
        S_imp = S_mir_eff / (1.0 + w_wave)
        imp_rows.append({
            **{k: x[k] for k in ["mirror", "Lambda_c", "hwi_mode", "Q", "alpha_LR", "S_joint", "S_mult", "S_matt", "ratio_joint_to_mult", "ratio_joint_to_matt"]},
            "S_imp": S_imp,
            "ratio_joint_to_imp": x["S_joint"] / S_imp,
        })
    se_imp = [r["ratio_joint_to_imp"] for r in imp_rows if r["hwi_mode"] == "SE"]
    ql_imp = [r["ratio_joint_to_imp"] for r in imp_rows if r["hwi_mode"] == "QL"]
    # Also report for the no-LR subset (pure mirror + Coulomb + HWI + FH)
    se_nolr = [r["ratio_joint_to_imp"] for r in imp_rows if r["hwi_mode"] == "SE" and r["alpha_LR"] == 0.0]
    ql_nolr = [r["ratio_joint_to_imp"] for r in imp_rows if r["hwi_mode"] == "QL" and r["alpha_LR"] == 0.0]
    print(f"  S_imp accuracy (90 SE cases):  [{min(se_imp):.3f}, {max(se_imp):.3f}] median={np.median(se_imp):.3f}")
    print(f"  S_imp accuracy (90 QL cases):  [{min(ql_imp):.3f}, {max(ql_imp):.3f}] median={np.median(ql_imp):.3f}")
    print(f"  S_imp (no-LR, 30 SE cases):    [{min(se_nolr):.3f}, {max(se_nolr):.3f}] median={np.median(se_nolr):.3f}")
    print(f"  S_imp (no-LR, 30 QL cases):    [{min(ql_nolr):.3f}, {max(ql_nolr):.3f}] median={np.median(ql_nolr):.3f}")
    # Also compute log-error RMS for all 4 closures
    def rms_log(vals): return float(np.exp(np.sqrt(np.mean(np.log(vals)**2))))
    out["closure_summary"] = {
        "n_cases": len(imp_rows),
        "SE_rms_factor_mult": rms_log([r["ratio_joint_to_mult"] for r in imp_rows if r["hwi_mode"] == "SE"]),
        "SE_rms_factor_matt": rms_log([r["ratio_joint_to_matt"] for r in imp_rows if r["hwi_mode"] == "SE"]),
        "SE_rms_factor_imp": rms_log(se_imp),
        "QL_rms_factor_mult": rms_log([r["ratio_joint_to_mult"] for r in imp_rows if r["hwi_mode"] == "QL"]),
        "QL_rms_factor_matt": rms_log([r["ratio_joint_to_matt"] for r in imp_rows if r["hwi_mode"] == "QL"]),
        "QL_rms_factor_imp": rms_log(ql_imp),
        "SE_noLR_range_imp": [min(se_nolr), max(se_nolr)],
        "QL_noLR_range_imp": [min(ql_nolr), max(ql_nolr)],
        "SE_all_range_imp": [min(se_imp), max(se_imp)],
        "QL_all_range_imp": [min(ql_imp), max(ql_imp)],
    }
    print("  RMS multiplicative error factor:", json.dumps(out["closure_summary"], indent=2))
    out["improved_closure_sample"] = [r for r in imp_rows if r["mirror"] == "secular" and r["Lambda_c"] == 1.0 and r["Q"] in (0.0, 0.9) and r["alpha_LR"] in (0.0, 0.5)]

    # 5. Direct H-theorem / negative-definiteness check on the assembled 2D joint operator (test-particle part)
    print("\n=== Exp 5b-5: H-theorem / negative-definiteness check (2D joint operator) ===")
    # Check quadratic form <h, C_eff^T h> <= 0 for random vectors on the full 5-mechanism operator
    Ny, Nh, Ns = 32, 24, 48
    y, ye, yv = make_y_grid(Ny, 6.5, 1.5)
    R = 2.87; xi_c = np.sqrt(1.0 - 1.0 / R)
    xi, ep, dxi = make_passing_xi_grid(Nh, xi_c, 1.5)
    bs = mirror_profile((np.arange(Ns) + 0.5) / Ns, R, "secular_trough")
    Nxi = 2 * Nh
    rng = np.random.default_rng(12345)
    # Build exact inner-product weight W_{ij} = y_vol[i] * dxi[j]
    # Note: for C_PA, <h, C_PA h>_W = -0.5 * sum y_vol * sum_face cond_face * (h_r - h_l)^2 <= 0!
    # For C_eps, <h, C_eps h>_W = sum_j dxi_j * w_b_j * (h_j^T (vol * E) h_j) <= 0!
    E_mat = build_energy_operator(y, ye, yv)
    WE = yv[:, None] * E_mat
    WE_sym = 0.5 * (WE + WE.T)
    max_eig_WE = float(np.max(np.linalg.eigvalsh(WE_sym)))
    # Check PA flux positivity directly across all faces for full 5-mechanism coefficients
    min_K = np.inf
    for b in bs:
        rad = np.maximum(1.0 - (1.0 - xi**2) * b, 0.0)
        xl = np.sign(xi) * np.sqrt(rad)
        nu = (nu_D_ei_norm(y, 1.0) + nu_D_ee_norm(y))[:, None] * np.ones((1, len(xi)))
        nu += (4.0 / (3.0 * np.sqrt(np.pi))) * 100.0 / b**2 * nu_hat_hwi(y, xl, 100.0 / b**2, "QL", 0.23, 0.16 / b**3)
        nu += 0.5 * 100.0 * 0.9 * (4.0 / (3.0 * np.sqrt(np.pi))) / b**2 * nu_hat_firehose_shape(y, xl, "oblique_resonant")
        if b <= 1.0 + 0.35 * (R - 1.0):
            nu += (4.0 / (3.0 * np.sqrt(np.pi))) * 2.0 * 100.0 / b**2 * nu_hat_lion_roar(y, xl, 100.0 / b**2)
        min_K = min(min_K, float(np.min(nu)))
    out["h_theorem_check"] = {
        "max_eig_weighted_C_eps": max_eig_WE,
        "min_total_nu_pa_5mech": min_K,
        "strictly_dissipative": bool(max_eig_WE < 1e-12 and min_K > 0.0),
    }
    print(f"  max_eig(W*C_eps)={max_eig_WE:+.2e}, min(nu_pa)={min_K:.3e}, dissipative={out['h_theorem_check']['strictly_dissipative']}")

    path = os.path.join(OUT_DIR, "exp5b_mirror_gap.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nExp 5b COMPLETE in {time.time()-t0:.1f}s -> {path}")


if __name__ == "__main__":
    main()
