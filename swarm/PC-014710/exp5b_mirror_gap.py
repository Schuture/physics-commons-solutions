#!/usr/bin/env python3
"""
Exp 5b: Quantitative study of:
  1. Imposed-amplitude (c_B = 1) mirror-trapping regularization of Yerger's (2025) 90-deg gap;
  2. Spectral-cutoff (k_max * rho_e) and cold-plasma dispersion (Yerger Eq. 69) audits,
     showing uniform-field collisionless QL has no finite solution for k_max*rho_e <= 40
     (below 2*sqrt(beta_e/alpha_w) = 41.7) while mirrored QL/SE ~ 2.30 (R=2.57) and 2.28 (R=2.87)
     are cutoff-insensitive;
  3. Self-consistent HWI marginal-stability amplitude c_B^sat in mirrored fields:
     headline local-trough flux threshold beta_{e,min} q_{||,min}/q_fs <= q_crit*
     (= 2.1215, corresponding to beta_e <q_||>_V/q_fs <= q_crit*/<1/b>_s), with
     flux-tube-averaged threshold kept alongside for comparison; across all 90 unique
     parameter combinations of Exp 5 and an extended transition slice, plus the updated
     fit-free self-consistent closure S_sat = min(S_imp(w_nonHWI), S_crit^trough);
  4. Angular convergence, n=0 denominator floor audit, imposed-amplitude S_imp closure
     summary across all 180 Exp 5 runs, and operator H-theorem / dissipativity check.
"""
from __future__ import annotations
import json, os, time
import numpy as np

import ce_operator_solver as cos
from ce_operator_solver import (
    OperatorConfig, solve_ce_2d, solve_self_consistent_hwi,
    mirror_geometry_stats, mirror_profile,
    make_y_grid, make_passing_xi_grid, build_energy_operator,
    nu_D_ei_norm, nu_D_ee_norm, nu_hat_hwi, nu_hat_firehose_shape, nu_hat_lion_roar,
)

OUT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
os.makedirs(OUT_DIR, exist_ok=True)


def _safe_solve(cfg: OperatorConfig):
    """Run solve_ce_2d, flagging singular or ill-conditioned solutions cleanly."""
    try:
        r = solve_ce_2d(cfg)
        if (not np.isfinite(r["beta_q_over_qfs"])) or r["rel_residual"] > 1e-4 or r["beta_q_over_qfs"] <= 0.0:
            return None, f"ill-conditioned (rel_res={r['rel_residual']:.2e})"
        return r, None
    except Exception as e:
        return None, f"{type(e).__name__}: {e}"


def run_gl_quadrature_verification(kmax_audit, cold_audit, sc_sweep, Ny=96, Nxi=96, Ns=128):
    """
    Completely independent matrix-free Gauss-Legendre analytical quadrature solver
    for the collisionless bounce-averaged HWI + mirror equation (integrating by parts
    using h(+-xi_c) = 0, with zero calls to solve_ce_2d).
    """
    ty, wy = np.polynomial.legendre.leggauss(Ny)
    uy = 0.5 * (ty + 1.0)
    y = 7.5 * uy**1.5
    dy_w = 7.5 * 1.5 * uy**0.5 * (0.5 * wy)
    fM = np.pi**(-1.5) * np.exp(-y**2)
    y4f = y**4 * fM * dy_w
    y6f = y**6 * fM * dy_w

    def _eval(R, shape, mode, kmax=15.0, cold=False, beta_e=100.0, alpha_w=0.23):
        xi_c = float(np.sqrt(1.0 - 1.0 / R)) if R > 1.0 else 0.0
        tx, wx = np.polynomial.legendre.leggauss(Nxi)
        ux = 0.5 * (tx + 1.0)
        xi_p = xi_c + (1.0 - xi_c) * ux**1.5
        dxi_w = (1.0 - xi_c) * 1.5 * ux**0.5 * (0.5 * wx)
        s = (np.arange(Ns) + 0.5) / Ns
        bs = mirror_profile(s, R, shape) if R > 1.0 else np.ones(1)
        inv_b_avg = float(np.mean(1.0 / bs))
        K_hat = {1: np.zeros((Ny, Nxi)), -1: np.zeros((Ny, Nxi))}
        S_hat = {1: np.zeros((Ny, Nxi)), -1: np.zeros((Ny, Nxi))}
        for b in bs:
            xabs = np.sqrt(np.maximum(1.0 - (1.0 - xi_p**2) * b, 0.0))
            for sig in (-1, 1):
                nh = nu_hat_hwi(y, sig * xabs, beta_e / b**2, mode=mode, alpha_w=alpha_w, kmax_hwi=kmax, cold_dispersion=cold)
                K_hat[sig] += (xabs / b**3) * nh / len(bs)
                S_hat[sig] += (1.0 / b) * nh / len(bs)
        w_ang = 0.5 * (1.0 - xi_p**2) * xi_p * dxi_w
        A_diff = (1.0 / K_hat[-1] + 1.0 / K_hat[1]) @ w_ang
        A_adv = (S_hat[-1] / K_hat[-1] + S_hat[1] / K_hat[1]) @ w_ang
        jT = float(np.sum(y4f * (y**2 - 2.5) * A_diff))
        jE = float(-np.sum(y4f * A_diff))
        jW = float(2.0 * alpha_w * np.sum(y4f * A_adv))
        eps_E_T = -jT / jE
        eps_E_W = -jW / jE
        pref = 2.0 * np.pi / inv_b_avg
        bq_diff = pref * float(np.sum(y6f * (y**2 - 2.5 - eps_E_T) * A_diff))
        bq_adv = pref * float(np.sum(y6f * (2.0 * alpha_w * A_adv - eps_E_W * A_diff)))
        return bq_diff + bq_adv, bq_diff, bq_adv

    q_ref_gl, _, _ = _eval(1.0, "sin2", "SE", kmax=15.0)
    ka_map = {(r["case"], r["kmax_hwi"]): r for r in kmax_audit}
    cd_map = {r["case"]: r for r in cold_audit}
    sc_map = {(r["threshold_mode"], r["shape"], r["R"]): r for r in sc_sweep}
    rows = []
    for cname, shape, R in [("sin2_R2.57_noC", "sin2", 2.57), ("sin4_R2.87_noC", "secular_trough", 2.87)]:
        for km, cold, tag in [(15.0, False, "kmax15"), (None, False, "kmax_inf"), (None, True, "cold_Eq69")]:
            q_ql, qd_ql, qa_ql = _eval(R, shape, "QL", kmax=km, cold=cold)
            q_se, qd_se, qa_se = _eval(R, shape, "SE", kmax=km, cold=cold)
            ref = cd_map[cname] if cold else ka_map[(cname, km)]
            row = {
                "shape": shape, "R": R, "tag": tag,
                "GL_QL_over_SE": q_ql / q_se, "PDE_QL_over_SE": ref["QL_over_SE"],
                "rel_diff_QL_over_SE": (q_ql / q_se - ref["QL_over_SE"]) / ref["QL_over_SE"],
                "GL_bq_QL": q_ql, "PDE_bq_QL": ref["bq_QL"],
                "GL_bq_SE": q_se, "PDE_bq_SE": ref["bq_SE"],
            }
            if tag == "kmax15":
                sc_tr = sc_map[("trough", shape, R)]
                sc_fa = sc_map[("flux_avg", shape, R)]
                inv_b_gl = float(np.mean(1.0 / mirror_profile((np.arange(Ns) + 0.5) / Ns, R, shape)))
                q_tgt_tr = q_ref_gl / inv_b_gl
                cB_se_tr = qd_se / (q_tgt_tr - qa_se)
                cB_ql_tr = qd_ql / (q_tgt_tr - qa_ql)
                cB_se_fa = qd_se / (q_ref_gl - qa_se)
                cB_ql_fa = qd_ql / (q_ref_gl - qa_ql)
                row["GL_cB_sat_SE_trough"] = cB_se_tr
                row["PDE_cB_sat_SE_trough"] = sc_tr["cB_sat_SE"]
                row["rel_diff_cB_SE_trough"] = (cB_se_tr - sc_tr["cB_sat_SE"]) / sc_tr["cB_sat_SE"]
                row["GL_cB_sat_QL_trough"] = cB_ql_tr
                row["PDE_cB_sat_QL_trough"] = sc_tr["cB_sat_QL_kmax15"]
                row["rel_diff_cB_QL_trough"] = (cB_ql_tr - sc_tr["cB_sat_QL_kmax15"]) / sc_tr["cB_sat_QL_kmax15"]
                row["GL_cB_sat_SE_fluxavg"] = cB_se_fa
                row["PDE_cB_sat_SE_fluxavg"] = sc_fa["cB_sat_SE"]
                row["rel_diff_cB_SE_fluxavg"] = (cB_se_fa - sc_fa["cB_sat_SE"]) / sc_fa["cB_sat_SE"]
                row["GL_cB_sat_QL_fluxavg"] = cB_ql_fa
                row["PDE_cB_sat_QL_fluxavg"] = sc_fa["cB_sat_QL_kmax15"]
                row["rel_diff_cB_QL_fluxavg"] = (cB_ql_fa - sc_fa["cB_sat_QL_kmax15"]) / sc_fa["cB_sat_QL_kmax15"]
            rows.append(row)
    return {"GL_q_crit_beta": q_ref_gl, "rows": rows}


def main():
    t0 = time.time()
    out = {}

    # Cache oblique_resonant firehose evaluations across repeated calls
    _fh_cache = {}
    _orig_fh = cos.nu_hat_firehose_shape
    def _fast_fh(y, xi, mode="isotropic"):
        if mode == "isotropic":
            return np.ones((len(y), len(xi)))
        key = (len(y), xi.tobytes(), mode)
        if key not in _fh_cache:
            _fh_cache[key] = _orig_fh(y, xi, mode)
        return _fh_cache[key]
    cos.nu_hat_firehose_shape = _fast_fh

    # ------------------------------------------------------------------
    # 1. Imposed-amplitude (c_B = 1) mirror-trapping sweep
    # ------------------------------------------------------------------
    print("=== Exp 5b-1: Imposed-amplitude (c_B=1) mirror-trapping regularization ===")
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
                    include_Coulomb=inc_c, kmax_hwi=None,
                ))
                rs = solve_ce_2d(OperatorConfig(
                    Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=shape,
                    Z=1.0, beta_e=100.0, Lambda_c=lc, hwi_mode="SE", eta_HWI=0.16,
                    include_Coulomb=inc_c, kmax_hwi=None,
                ))
                # Also check kmax_hwi = 15.0 (strictly cutting unphysical k >= 20.85 tail)
                rq15, err15 = _safe_solve(OperatorConfig(
                    Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=shape,
                    Z=1.0, beta_e=100.0, Lambda_c=lc, hwi_mode="QL", eta_HWI=0.16,
                    include_Coulomb=inc_c, kmax_hwi=15.0,
                ))
                row = {
                    "shape": shape, "R": R, "xi_c": st["xi_c"], "S_D": st["S_D"],
                    "inv_b_avg": st["inv_b_avg"],
                    "Lambda_c": lc, "include_Coulomb": inc_c,
                    "amplitude_mode": "imposed_cB_1",
                    "bq_QL_unbounded_tail": rq["beta_q_over_qfs"],
                    "bq_QL_adv": rq["beta_q_adv_over_qfs"],
                    "bq_QL_kmax15": None if rq15 is None else rq15["beta_q_over_qfs"],
                    "kmax15_status": "finite" if rq15 is not None else err15,
                    "bq_SE": rs["beta_q_over_qfs"],
                    "bq_SE_adv": rs["beta_q_adv_over_qfs"],
                    "QL_over_SE_unbounded_tail": rq["q_tot_over_qfs"] / rs["q_tot_over_qfs"],
                    "QL_over_SE_kmax15": None if rq15 is None else (rq15["q_tot_over_qfs"] / rs["q_tot_over_qfs"]),
                    "SE_over_SD_unif": (rs["beta_q_over_qfs"] / (st["S_D"] * 2.121547)) if R > 1 else 1.0,
                }
                gap_rows.append(row)
                if lc in (1.0, 100.0):
                    q15s = "NO_FINITE_SOL" if rq15 is None else f"{rq15['beta_q_over_qfs']:7.3f} (QL/SE={row['QL_over_SE_kmax15']:.2f})"
                    print(f"  {shape:14s} R={R:4.2f} L={lc:5.1f} (C={str(inc_c):5s}): "
                          f"SE={rs['beta_q_over_qfs']:5.3f} | QL(kmax=15)={q15s} | QL(inf)={rq['beta_q_over_qfs']:7.3f}")
    out["mirror_gap_closure"] = gap_rows

    # ------------------------------------------------------------------
    # 2. Spectral-cutoff (k_max * rho_e) & cold-plasma dispersion audits
    # ------------------------------------------------------------------
    print("\n=== Exp 5b-2: Spectral-cutoff k_max*rho_e audit (beta_e=100) ===")
    kmax_list = [5.0, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 60.0, None]
    kmax_cases = [
        ("uniform_noC", "sin2", 1.0, 100.0, False),
        ("uniform_C_L100", "sin2", 1.0, 100.0, True),
        ("uniform_C_L1", "sin2", 1.0, 1.0, True),
        ("sin2_R2.57_noC", "sin2", 2.57, 100.0, False),
        ("sin2_R2.57_C_L100", "sin2", 2.57, 100.0, True),
        ("sin2_R2.57_C_L1", "sin2", 2.57, 1.0, True),
        ("sin4_R2.87_noC", "secular_trough", 2.87, 100.0, False),
        ("sin4_R2.87_C_L100", "secular_trough", 2.87, 100.0, True),
    ]
    kmax_rows = []
    for cname, shape, R, lc, inc_c in kmax_cases:
        for km in kmax_list:
            rq, err = _safe_solve(OperatorConfig(
                Ny=64, Nxi_half=64, Ns=96 if R > 1 else 1, R_mirror=R, mirror_shape=shape,
                Z=1.0, beta_e=100.0, Lambda_c=lc, hwi_mode="QL", include_Coulomb=inc_c, kmax_hwi=km,
            ))
            rs = solve_ce_2d(OperatorConfig(
                Ny=64, Nxi_half=64, Ns=96 if R > 1 else 1, R_mirror=R, mirror_shape=shape,
                Z=1.0, beta_e=100.0, Lambda_c=lc, hwi_mode="SE", include_Coulomb=inc_c, kmax_hwi=km,
            ))
            kmax_rows.append({
                "case": cname, "shape": shape, "R": R, "Lambda_c": lc, "include_Coulomb": inc_c,
                "kmax_hwi": km,
                "finite_QL": rq is not None,
                "status_QL": "finite" if rq is not None else err,
                "bq_QL": None if rq is None else rq["beta_q_over_qfs"],
                "bq_SE": rs["beta_q_over_qfs"],
                "QL_over_SE": None if rq is None else (rq["beta_q_over_qfs"] / rs["beta_q_over_qfs"]),
                "rel_res_QL": None if rq is None else rq["rel_residual"],
            })
        fin_vals = [(r["kmax_hwi"], r["QL_over_SE"]) for r in kmax_rows if r["case"] == cname]
        s_summary = ", ".join(f"{('inf' if k is None else int(k))}:{'NONE' if v is None else f'{v:.2f}'}" for k, v in fin_vals)
        print(f"  {cname:20s}: QL/SE = {s_summary}")
    out["kmax_cutoff_audit"] = kmax_rows

    print("\n=== Exp 5b-2b: Cold-plasma whistler dispersion relation (Yerger Eq. 69) audit ===")
    cold_rows = []
    for cname, shape, R, lc, inc_c in [
        ("uniform_noC", "sin2", 1.0, 100.0, False),
        ("uniform_C_L1", "sin2", 1.0, 1.0, True),
        ("sin2_R2.57_noC", "sin2", 2.57, 100.0, False),
        ("sin2_R2.57_C_L100", "sin2", 2.57, 100.0, True),
        ("sin4_R2.87_noC", "secular_trough", 2.87, 100.0, False),
        ("sin4_R2.87_C_L100", "secular_trough", 2.87, 100.0, True),
    ]:
        rq, err = _safe_solve(OperatorConfig(
            Ny=64, Nxi_half=64, Ns=96 if R > 1 else 1, R_mirror=R, mirror_shape=shape,
            Z=1.0, beta_e=100.0, Lambda_c=lc, hwi_mode="QL", include_Coulomb=inc_c, cold_dispersion=True,
        ))
        rs = solve_ce_2d(OperatorConfig(
            Ny=64, Nxi_half=64, Ns=96 if R > 1 else 1, R_mirror=R, mirror_shape=shape,
            Z=1.0, beta_e=100.0, Lambda_c=lc, hwi_mode="SE", include_Coulomb=inc_c, cold_dispersion=True,
        ))
        cold_rows.append({
            "case": cname, "shape": shape, "R": R, "Lambda_c": lc, "include_Coulomb": inc_c,
            "finite_QL": rq is not None,
            "status_QL": "finite" if rq is not None else err,
            "bq_QL": None if rq is None else rq["beta_q_over_qfs"],
            "bq_SE": rs["beta_q_over_qfs"],
            "QL_over_SE": None if rq is None else (rq["beta_q_over_qfs"] / rs["beta_q_over_qfs"]),
        })
        qstr = "NO_FINITE_SOL" if rq is None else f"{rq['beta_q_over_qfs']:.4f} (QL/SE={cold_rows[-1]['QL_over_SE']:.3f})"
        print(f"  {cname:20s}: SE={rs['beta_q_over_qfs']:.4f}, QL={qstr}")
    out["cold_dispersion_audit"] = cold_rows

    print("\n=== Exp 5b-2c: Uniform-B Coulomb phase slice k_max sensitivity (beta_e=100) ===")
    exp3_kmax = []
    for bL in [0.5, 1.0, 3.0, 10.0, 30.0, 100.0, 300.0]:
        lc = bL / 100.0
        row = {"beta_Lambda_c": bL, "Lambda_c": lc}
        for km in [5.0, 10.0, 15.0, 40.0, None]:
            kkey = "inf" if km is None else str(int(km))
            rq = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=64, Z=1.0, beta_e=100.0, Lambda_c=lc, hwi_mode="QL", kmax_hwi=km))
            rs = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=64, Z=1.0, beta_e=100.0, Lambda_c=lc, hwi_mode="SE", kmax_hwi=km))
            row[f"QL_over_SE_kmax_{kkey}"] = rq["q_tot_over_qfs"] / rs["q_tot_over_qfs"]
            row[f"bq_QL_kmax_{kkey}"] = rq["beta_q_over_qfs"]
        exp3_kmax.append(row)
        print(f"  b*L={bL:6.2f}: QL/SE(kmax=5,10,15,40,inf) = "
              f"{row['QL_over_SE_kmax_5']:.2f}, {row['QL_over_SE_kmax_10']:.2f}, "
              f"{row['QL_over_SE_kmax_15']:.2f}, {row['QL_over_SE_kmax_40']:.2f}, {row['QL_over_SE_kmax_inf']:.2f}")
    out["exp3_kmax_audit"] = exp3_kmax

    # ------------------------------------------------------------------
    # 3. Self-consistent HWI marginal-stability amplitude c_B^sat
    # ------------------------------------------------------------------
    print("\n=== Exp 5b-3: Self-consistent HWI amplitude c_B^sat (collisionless mirrors) ===")
    r_ref_unif = solve_ce_2d(OperatorConfig(
        Ny=64, Nxi_half=64, Ns=1, R_mirror=1.0, beta_e=100.0, Lambda_c=100.0,
        hwi_mode="SE", c_B=1.0, include_Coulomb=False,
    ))
    q_crit_beta = float(r_ref_unif["beta_q_over_qfs"])
    print(f"  Uniform-field SE marginal reference: q_crit* = beta_e * q / q_fs = {q_crit_beta:.5f}")

    # Direct check of scaling c_B = 0.27/0.135 (flux_avg) and 0.167/0.092 (local-trough)
    r_chk_257 = solve_ce_2d(OperatorConfig(
        Ny=64, Nxi_half=64, Ns=96, R_mirror=2.57, mirror_shape="sin2",
        beta_e=100.0, Lambda_c=100.0, hwi_mode="SE", c_B=0.27, include_Coulomb=False,
    ))
    r_chk_287 = solve_ce_2d(OperatorConfig(
        Ny=64, Nxi_half=64, Ns=96, R_mirror=2.87, mirror_shape="secular_trough",
        beta_e=100.0, Lambda_c=100.0, hwi_mode="SE", c_B=0.135, include_Coulomb=False,
    ))
    r_chk_257_tr = solve_ce_2d(OperatorConfig(
        Ny=64, Nxi_half=64, Ns=96, R_mirror=2.57, mirror_shape="sin2",
        beta_e=100.0, Lambda_c=100.0, hwi_mode="SE", c_B=0.167, include_Coulomb=False,
    ))
    r_chk_287_tr = solve_ce_2d(OperatorConfig(
        Ny=64, Nxi_half=64, Ns=96, R_mirror=2.87, mirror_shape="secular_trough",
        beta_e=100.0, Lambda_c=100.0, hwi_mode="SE", c_B=0.092, include_Coulomb=False,
    ))
    out["reviewer_scaling_check"] = {
        "q_crit_beta_ref": q_crit_beta,
        "sin2_R2.57_cB_0.27_bq": r_chk_257["beta_q_over_qfs"],
        "sin2_R2.57_cB_0.27_bq_trough": r_chk_257["beta_min_q_min_over_qfs"],
        "sin4_R2.87_cB_0.135_bq": r_chk_287["beta_q_over_qfs"],
        "sin4_R2.87_cB_0.135_bq_trough": r_chk_287["beta_min_q_min_over_qfs"],
        "sin2_R2.57_cB_0.167_bq": r_chk_257_tr["beta_q_over_qfs"],
        "sin2_R2.57_cB_0.167_bq_trough": r_chk_257_tr["beta_min_q_min_over_qfs"],
        "sin4_R2.87_cB_0.092_bq": r_chk_287_tr["beta_q_over_qfs"],
        "sin4_R2.87_cB_0.092_bq_trough": r_chk_287_tr["beta_min_q_min_over_qfs"],
    }
    print(f"  Direct check (trough): sin2 cB=0.167 -> bq_tr={r_chk_257_tr['beta_min_q_min_over_qfs']:.4f} (bq_V={r_chk_257_tr['beta_q_over_qfs']:.3f}); "
          f"sin4 cB=0.092 -> bq_tr={r_chk_287_tr['beta_min_q_min_over_qfs']:.4f} (bq_V={r_chk_287_tr['beta_q_over_qfs']:.3f})")

    sc_mirror_rows = []
    for tmode in ["trough", "flux_avg"]:
        for shape, R in [("sin2", 1.0), ("sin2", 1.05), ("sin2", 1.1), ("sin2", 1.2),
                         ("sin2", 1.5), ("sin2", 2.0), ("sin2", 2.57), ("sin2", 3.5),
                         ("secular_trough", 2.87)]:
            st = mirror_geometry_stats(R, shape, Ns=1024)
            sc_se = solve_self_consistent_hwi(OperatorConfig(
                Ny=64, Nxi_half=64, Ns=96 if R > 1 else 1, R_mirror=R, mirror_shape=shape,
                beta_e=100.0, Lambda_c=100.0, hwi_mode="SE", include_Coulomb=False, kmax_hwi=15.0,
            ), q_crit_beta=q_crit_beta, threshold_mode=tmode)
            sc_ql15 = solve_self_consistent_hwi(OperatorConfig(
                Ny=64, Nxi_half=64, Ns=96 if R > 1 else 1, R_mirror=R, mirror_shape=shape,
                beta_e=100.0, Lambda_c=100.0, hwi_mode="QL", include_Coulomb=False, kmax_hwi=15.0,
            ), q_crit_beta=q_crit_beta, threshold_mode=tmode)
            sc_qlinf = solve_self_consistent_hwi(OperatorConfig(
                Ny=64, Nxi_half=64, Ns=96 if R > 1 else 1, R_mirror=R, mirror_shape=shape,
                beta_e=100.0, Lambda_c=100.0, hwi_mode="QL", include_Coulomb=False, kmax_hwi=None,
            ), q_crit_beta=q_crit_beta, threshold_mode=tmode)
            sc_ql15_tc = None
            if R > 1.0:
                sc_ql15_tc = solve_self_consistent_hwi(OperatorConfig(
                    Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=shape,
                    beta_e=100.0, Lambda_c=100.0, hwi_mode="QL", include_Coulomb=True, kmax_hwi=15.0,
                ), q_crit_beta=q_crit_beta, threshold_mode=tmode)
            row = {
                "threshold_mode": tmode, "shape": shape, "R": R,
                "xi_c": st["xi_c"], "S_D": st["S_D"], "inv_b_avg": st["inv_b_avg"],
                "target_bq": sc_se["target_bq"],
                "cB_sat_SE": sc_se["c_B_sat"],
                "bq_sat_SE": sc_se["bq_sat"],
                "bq_trough_sat_SE": st["inv_b_avg"] * sc_se["bq_sat"],
                "cB_sat_QL_kmax15": None if not sc_ql15["converged"] else sc_ql15["c_B_sat"],
                "cB_sat_QL_kmax15_traceC": None if (sc_ql15_tc is None or not sc_ql15_tc["converged"]) else sc_ql15_tc["c_B_sat"],
                "cB_sat_QL_unbounded": None if not sc_qlinf["converged"] else sc_qlinf["c_B_sat"],
                "ratio_cB_QL_to_SE_kmax15": None if not sc_ql15["converged"] else (sc_ql15["c_B_sat"] / sc_se["c_B_sat"]),
            }
            sc_mirror_rows.append(row)
            q15s = "NO_SOL" if row["cB_sat_QL_kmax15"] is None else f"{row['cB_sat_QL_kmax15']:.4f}"
            qtc = "" if row["cB_sat_QL_kmax15_traceC"] is None else f" (traceC={row['cB_sat_QL_kmax15_traceC']:.4f})"
            print(f"  [{tmode:8s}] {shape:14s} R={R:4.2f} (target_bqV={row['target_bq']:.3f}): "
                  f"cB_SE={row['cB_sat_SE']:.4f} | cB_QL(kmax15)={q15s}{qtc}")
    out["self_consistent_mirror_sweep"] = sc_mirror_rows

    # Fast beta_e scaling check across beta_e in {40, 100, 200, 400} at kmax = sqrt(beta_e) and inf
    print("\n=== Exp 5b-3a: beta_e scaling of QL/SE and c_B^sat at k_max*rho_e = sqrt(beta_e) ===")
    beta_rows = []
    for beta in [40.0, 100.0, 200.0, 400.0]:
        sqb = float(np.sqrt(beta))
        r_ref_b = solve_ce_2d(OperatorConfig(
            Ny=64, Nxi_half=64, Ns=1, R_mirror=1.0, beta_e=beta, Lambda_c=100.0,
            hwi_mode="SE", c_B=1.0, include_Coulomb=False,
        ))
        qc_b = float(r_ref_b["beta_q_over_qfs"])
        for shape, R in [("sin2", 2.57), ("secular_trough", 2.87)]:
            inv_b_s = mirror_geometry_stats(R, shape, Ns=1024)["inv_b_avg"]
            qc_tr_b = qc_b / inv_b_s
            for km_lab, km in [("sqrt_beta", sqb), ("inf", None)]:
                rs = solve_ce_2d(OperatorConfig(
                    Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=shape,
                    beta_e=beta, Lambda_c=100.0, hwi_mode="SE", include_Coulomb=False, kmax_hwi=km,
                ))
                rq = solve_ce_2d(OperatorConfig(
                    Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=shape,
                    beta_e=beta, Lambda_c=100.0, hwi_mode="QL", include_Coulomb=False, kmax_hwi=km,
                ))
                cB_se_tr = float(rs["beta_q_diff_over_qfs"] / (qc_tr_b - rs["beta_q_adv_over_qfs"]))
                cB_ql_tr = float(rq["beta_q_diff_over_qfs"] / (qc_tr_b - rq["beta_q_adv_over_qfs"]))
                cB_se_fa = float(rs["beta_q_diff_over_qfs"] / (qc_b - rs["beta_q_adv_over_qfs"]))
                cB_ql_fa = float(rq["beta_q_diff_over_qfs"] / (qc_b - rq["beta_q_adv_over_qfs"]))
                beta_rows.append({
                    "beta_e": beta, "sqrt_beta": sqb, "q_crit_beta": qc_b,
                    "shape": shape, "R": R, "kmax_label": km_lab, "kmax_hwi": km,
                    "QL_over_SE": float(rq["beta_q_over_qfs"] / rs["beta_q_over_qfs"]),
                    "cB_sat_SE_trough": cB_se_tr, "cB_sat_QL_trough": cB_ql_tr,
                    "cB_sat_SE_fluxavg": cB_se_fa, "cB_sat_QL_fluxavg": cB_ql_fa,
                })
        s4 = [r for r in beta_rows if r["beta_e"] == beta and r["kmax_label"] == "sqrt_beta"]
        print(f"  beta_e={beta:5.1f} (kmax=sqrt(b)={sqb:5.2f}): "
              f"sin2 QL/SE={s4[0]['QL_over_SE']:.3f} cB_tr={s4[0]['cB_sat_SE_trough']:.4f}/{s4[0]['cB_sat_QL_trough']:.4f} | "
              f"sin4 QL/SE={s4[1]['QL_over_SE']:.3f} cB_tr={s4[1]['cB_sat_SE_trough']:.4f}/{s4[1]['cB_sat_QL_trough']:.4f}")
    out["beta_scaling_audit"] = beta_rows

    # Self-consistent 5-mechanism study across ALL 90 unique Exp 5 parameter points + extended transition slice
    # Headline: local-trough flux threshold; flux-tube-averaged stored alongside for comparison.
    print("\n=== Exp 5b-3b: Self-consistent HWI saturation across all 90 Exp 5 configs (headline: local-trough) ===")
    e5 = json.load(open(os.path.join(OUT_DIR, "exp5_joint_nonsep.json")))
    SD_map = {"secular": mirror_geometry_stats(2.87, "secular_trough")["S_D"],
              "saturated": mirror_geometry_stats(2.57, "sin2")["S_D"]}
    invb_map = {"secular": mirror_geometry_stats(2.87, "secular_trough")["inv_b_avg"],
                "saturated": mirror_geometry_stats(2.57, "sin2")["inv_b_avg"]}
    shape_map = {"secular": ("secular_trough", 2.87), "saturated": ("sin2", 2.57)}
    se_e5_rows = [r for r in e5["rows"] if r["hwi_mode"] == "SE"]

    def rms_log(vals):
        return float(np.exp(np.sqrt(np.mean(np.log(vals)**2))))

    def _run_5mech_for_mode(tmode: str):
        rows_m = []
        n_act = 0
        for x in se_e5_rows:
            shape, R = shape_map[x["mirror"]]
            S_mir, S_D, invb = x["S_mir"], SD_map[x["mirror"]], invb_map[x["mirror"]]
            cfg_se = OperatorConfig(
                Ny=64, Nxi_half=48, Ns=64, R_mirror=R, mirror_shape=shape,
                Z=1.0, beta_e=100.0, Lambda_c=x["Lambda_c"], hwi_mode="SE",
                Q_firehose=x["Q"], fh_mode="oblique_resonant", alpha_LR=x["alpha_LR"], b_crit_frac=0.35,
                kmax_hwi=15.0,
            )
            sc_se = solve_self_consistent_hwi(cfg_se, q_crit_beta=q_crit_beta, threshold_mode=tmode)
            if sc_se["hwi_active"]:
                n_act += 1
                cfg_ql = OperatorConfig(
                    Ny=64, Nxi_half=48, Ns=64, R_mirror=R, mirror_shape=shape,
                    Z=1.0, beta_e=100.0, Lambda_c=x["Lambda_c"], hwi_mode="QL",
                    Q_firehose=x["Q"], fh_mode="oblique_resonant", alpha_LR=x["alpha_LR"], b_crit_frac=0.35,
                    kmax_hwi=15.0,
                )
                cB_ql = solve_self_consistent_hwi(cfg_ql, q_crit_beta=q_crit_beta, threshold_mode=tmode)["c_B_sat"]
            else:
                cB_ql = 0.0

            w_non = (1.0 / x["S_FH"] - 1.0) + (1.0 / x["S_LR_rel"] - 1.0) * (S_D / S_mir)
            S0_imp = (S_mir + w_non * S_D) / (1.0 + w_non)**2
            q_eff = (q_crit_beta / invb) if tmode == "trough" else q_crit_beta
            S_crit = (2.0 * q_eff) / (3.2028 * 100.0 * x["Lambda_c"])
            if S0_imp <= S_crit:
                S_sat_pred = S0_imp
                cB_pred = 0.0
            else:
                S_sat_pred = S_crit
                Bq = 2.0 * S_crit - S_D
                Cq = S_crit - S_mir
                w_req = (-Bq + np.sqrt(max(Bq * Bq - 4.0 * S_crit * Cq, 0.0))) / (2.0 * S_crit)
                cB_pred = max(0.0, (w_req - w_non) / (1.0 / x["S_HWI"] - 1.0))

            rows_m.append({
                "mirror": x["mirror"], "R": R, "Lambda_c": x["Lambda_c"],
                "Q": x["Q"], "alpha_LR": x["alpha_LR"],
                "hwi_active": sc_se["hwi_active"],
                "bq_no_hwi": sc_se["bq_no_hwi"],
                "bq_trough_no_hwi": invb * sc_se["bq_no_hwi"],
                "bq_sat": sc_se["bq_sat"],
                "bq_trough_sat": invb * sc_se["bq_sat"],
                "S_sat": sc_se["S_kappa_sat"],
                "S_sat_pred": S_sat_pred,
                "ratio_S_sat_to_pred": sc_se["S_kappa_sat"] / S_sat_pred,
                "cB_sat_SE": sc_se["c_B_sat"],
                "cB_sat_QL_kmax15": cB_ql,
                "cB_pred_imp": cB_pred,
                "bq_imposed_SE_cB1": x["bq_joint"],
            })
        return rows_m, n_act

    sc_e5_rows, n_active = _run_5mech_for_mode("trough")
    sc_e5_fa, n_active_fa = _run_5mech_for_mode("flux_avg")

    sc_ratios = [r["ratio_S_sat_to_pred"] for r in sc_e5_rows]
    quenched_ratios = [r["ratio_S_sat_to_pred"] for r in sc_e5_rows if not r["hwi_active"]]
    active_rows = [r for r in sc_e5_rows if r["hwi_active"]]
    print(f"  [TROUGH] Exp 5 90 unique configs: HWI active in {n_active}/90, quenched (c_B=0) in {90-n_active}/90")
    print(f"  [TROUGH] Self-consistent closure S_sat_pred RMS factor (all 90): {rms_log(sc_ratios):.4f} "
          f"(range [{min(sc_ratios):.3f}, {max(sc_ratios):.3f}], median {np.median(sc_ratios):.3f})")
    print(f"  [TROUGH] Self-consistent closure RMS factor (82 quenched): {rms_log(quenched_ratios):.4f} "
          f"(range [{min(quenched_ratios):.3f}, {max(quenched_ratios):.3f}])")
    for ar in active_rows:
        print(f"    ACTIVE {ar['mirror']:9s} L={ar['Lambda_c']:4.2f}: bq0={ar['bq_no_hwi']:6.2f} -> "
              f"bq_sat={ar['bq_sat']:.3f} (tr={ar['bq_trough_sat']:.3f}), cB_SE={ar['cB_sat_SE']:.4f} (pred={ar['cB_pred_imp']:.4f}), "
              f"cB_QL={ar['cB_sat_QL_kmax15']:.4f} [imposed cB=1 gave bq={ar['bq_imposed_SE_cB1']:.3f}]")

    # Extended weak-Q / weak-alpha_LR transition slice at Lambda_c = 1.0 (trough headline)
    sc_trans = []
    for label in ["saturated", "secular"]:
        shape, R = shape_map[label]
        invb = invb_map[label]
        for Q, alr in [(0.0, 0.0), (0.05, 0.0), (0.10, 0.0), (0.15, 0.0), (0.20, 0.0), (0.30, 0.0),
                       (0.0, 0.02), (0.0, 0.05), (0.0, 0.10), (0.0, 0.20), (0.0, 0.50)]:
            cfg_se = OperatorConfig(
                Ny=64, Nxi_half=48, Ns=64, R_mirror=R, mirror_shape=shape,
                Z=1.0, beta_e=100.0, Lambda_c=1.0, hwi_mode="SE",
                Q_firehose=Q, fh_mode="oblique_resonant", alpha_LR=alr, b_crit_frac=0.35, kmax_hwi=15.0,
            )
            sc_se = solve_self_consistent_hwi(cfg_se, q_crit_beta=q_crit_beta, threshold_mode="trough")
            if sc_se["hwi_active"]:
                cfg_ql = OperatorConfig(
                    Ny=64, Nxi_half=48, Ns=64, R_mirror=R, mirror_shape=shape,
                    Z=1.0, beta_e=100.0, Lambda_c=1.0, hwi_mode="QL",
                    Q_firehose=Q, fh_mode="oblique_resonant", alpha_LR=alr, b_crit_frac=0.35, kmax_hwi=15.0,
                )
                cB_ql = solve_self_consistent_hwi(cfg_ql, q_crit_beta=q_crit_beta, threshold_mode="trough")["c_B_sat"]
            else:
                cB_ql = 0.0
            sc_trans.append({
                "mirror": label, "R": R, "Lambda_c": 1.0, "Q": Q, "alpha_LR": alr,
                "hwi_active": sc_se["hwi_active"],
                "bq_no_hwi": sc_se["bq_no_hwi"], "bq_trough_no_hwi": invb * sc_se["bq_no_hwi"],
                "bq_sat": sc_se["bq_sat"], "bq_trough_sat": invb * sc_se["bq_sat"],
                "cB_sat_SE": sc_se["c_B_sat"], "cB_sat_QL_kmax15": cB_ql,
            })

    S_mir_map = {
        "uniform": 1.0,
        "saturated": next(r["S_mir"] for r in se_e5_rows if r["mirror"] == "saturated"),
        "secular": next(r["S_mir"] for r in se_e5_rows if r["mirror"] == "secular"),
    }
    invb_all = {"uniform": 1.0, "saturated": invb_map["saturated"], "secular": invb_map["secular"]}
    onset_bL_trough = {k: float((2.0 * q_crit_beta / invb_all[k]) / (3.2028 * S_mir_map[k])) for k in S_mir_map}
    onset_bL_fluxavg = {k: float((2.0 * q_crit_beta) / (3.2028 * S_mir_map[k])) for k in S_mir_map}
    print("  HWI onset beta_e * Lambda_c (Q=0, aLR=0) [TROUGH]:", {k: round(v, 3) for k, v in onset_bL_trough.items()})
    print("  HWI onset beta_e * Lambda_c (Q=0, aLR=0) [FLUX_AVG]:", {k: round(v, 3) for k, v in onset_bL_fluxavg.items()})

    fa_ratios = [r["ratio_S_sat_to_pred"] for r in sc_e5_fa]
    out["self_consistent_5mech"] = {
        "threshold_mode": "trough",
        "q_crit_beta": q_crit_beta,
        "inv_b_avg": invb_map,
        "n_unique_configs": len(sc_e5_rows),
        "n_hwi_active": n_active,
        "n_hwi_quenched": len(sc_e5_rows) - n_active,
        "onset_beta_Lambda_c": onset_bL_trough,
        "onset_beta_Lambda_c_fluxavg": onset_bL_fluxavg,
        "sc_closure_rms_factor_all90": rms_log(sc_ratios),
        "sc_closure_range_all90": [min(sc_ratios), max(sc_ratios)],
        "sc_closure_median_all90": float(np.median(sc_ratios)),
        "sc_closure_rms_factor_quenched82": rms_log(quenched_ratios),
        "sc_closure_range_quenched82": [min(quenched_ratios), max(quenched_ratios)],
        "active_rows": active_rows,
        "all90_rows": sc_e5_rows,
        "transition_slice_L1": sc_trans,
        "flux_avg_comparison": {
            "n_hwi_active": n_active_fa,
            "n_hwi_quenched": len(sc_e5_fa) - n_active_fa,
            "sc_closure_rms_factor_all90": rms_log(fa_ratios),
            "active_rows": [r for r in sc_e5_fa if r["hwi_active"]],
        },
    }

    # Exp 5b-3c: HWI spatial-profile ablation along mirror (trough-only vs 1/b^2 vs const dB/B)
    print("\n=== Exp 5b-3c: HWI spatial-profile ablation along mirrors (beta_e=100) ===")
    orig_hwi_sp = cos.nu_hat_hwi
    spatial_rows = []
    for shape, R in [("sin2", 2.57), ("secular_trough", 2.87)]:
        b_crit = 1.0 + 0.35 * (R - 1.0)
        inv_b_s = mirror_geometry_stats(R, shape, Ns=1024)["inv_b_avg"]
        q_tgt_tr = q_crit_beta / inv_b_s
        for prof_name in ["trough_only", "const_dB_over_B"]:
            def _make_prof(pname, b0=100.0, bc=b_crit):
                def _fn(y, xi, beta_loc, mode="QL", alpha_w=0.23, eta_HWI=0.16, c_B=1.0, broad_factor=1.0, kmax_hwi=None, cold_dispersion=False):
                    bs_loc = float(np.sqrt(b0 / beta_loc))
                    if pname == "trough_only" and bs_loc > bc + 1e-9:
                        return np.zeros((len(y), len(xi)))
                    res = orig_hwi_sp(y, xi, beta_loc, mode, alpha_w, eta_HWI, c_B, broad_factor, kmax_hwi, cold_dispersion)
                    if pname == "const_dB_over_B":
                        return res * (bs_loc**3)
                    return res
                return _fn
            cos.nu_hat_hwi = _make_prof(prof_name)
            for km in [10.0, 15.0, 40.0, None]:
                rq, err = _safe_solve(OperatorConfig(
                    Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=shape,
                    beta_e=100.0, Lambda_c=100.0, hwi_mode="QL", include_Coulomb=False, kmax_hwi=km,
                ))
                rs = solve_ce_2d(OperatorConfig(
                    Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=shape,
                    beta_e=100.0, Lambda_c=100.0, hwi_mode="SE", include_Coulomb=False, kmax_hwi=km,
                ))
                rq_tc = solve_ce_2d(OperatorConfig(
                    Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=shape,
                    beta_e=100.0, Lambda_c=100.0, hwi_mode="QL", include_Coulomb=True, kmax_hwi=km,
                ))
                rs_tc = solve_ce_2d(OperatorConfig(
                    Ny=64, Nxi_half=64, Ns=96, R_mirror=R, mirror_shape=shape,
                    beta_e=100.0, Lambda_c=100.0, hwi_mode="SE", include_Coulomb=True, kmax_hwi=km,
                ))
                cB_se_tr = float(rs["beta_q_diff_over_qfs"] / (q_tgt_tr - rs["beta_q_adv_over_qfs"]))
                cB_ql_tr = None if rq is None else float(rq["beta_q_diff_over_qfs"] / (q_tgt_tr - rq["beta_q_adv_over_qfs"]))
                cB_se_fa = float(rs["beta_q_diff_over_qfs"] / (q_crit_beta - rs["beta_q_adv_over_qfs"]))
                cB_ql_fa = None if rq is None else float(rq["beta_q_diff_over_qfs"] / (q_crit_beta - rq["beta_q_adv_over_qfs"]))
                spatial_rows.append({
                    "shape": shape, "R": R, "profile": prof_name, "kmax_hwi": km,
                    "finite_QL_noC": rq is not None,
                    "bq_SE_noC": rs["beta_q_over_qfs"],
                    "QL_over_SE_noC": None if rq is None else float(rq["beta_q_over_qfs"] / rs["beta_q_over_qfs"]),
                    "QL_over_SE_traceC": float(rq_tc["beta_q_over_qfs"] / rs_tc["beta_q_over_qfs"]),
                    "cB_sat_SE_trough": cB_se_tr, "cB_sat_QL_trough": cB_ql_tr,
                    "cB_sat_SE_fluxavg": cB_se_fa, "cB_sat_QL_fluxavg": cB_ql_fa,
                })
                if km in (15.0, 40.0):
                    qns = "low-y" if rq is None else f"{spatial_rows[-1]['QL_over_SE_noC']:.3f}"
                    print(f"  {shape:14s} {prof_name:15s} km={int(km):2d}: QL/SE(noC)={qns:>5s}, (traceC)={spatial_rows[-1]['QL_over_SE_traceC']:.3f}, cB_SE(tr)={cB_se_tr:.4f}")
    cos.nu_hat_hwi = orig_hwi_sp
    out["hwi_spatial_ablation"] = spatial_rows

    # Exp 5b-3d: Sensitivity to marginal-stability threshold q_crit* in {1.5, 2.1215, 3.0}
    print("\n=== Exp 5b-3d: Threshold-value sensitivity q_crit* in {1.5, 2.1215, 3.0} (trough & flux_avg) ===")
    r_se_257 = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.57, mirror_shape="sin2", beta_e=100.0, Lambda_c=100.0, hwi_mode="SE", include_Coulomb=False))
    r_se_287 = solve_ce_2d(OperatorConfig(Ny=64, Nxi_half=64, Ns=96, R_mirror=2.87, mirror_shape="secular_trough", beta_e=100.0, Lambda_c=100.0, hwi_mode="SE", include_Coulomb=False))
    invb_257 = invb_map["saturated"]; invb_287 = invb_map["secular"]
    thresh_rows = []
    for qc in [1.5, q_crit_beta, 3.0]:
        n_act_tr = sum(1 for r in sc_e5_rows if r["bq_trough_no_hwi"] > qc)
        n_act_fa = sum(1 for r in sc_e5_rows if r["bq_no_hwi"] > qc)
        c1 = r_ref_unif["beta_q_diff_over_qfs"] / (qc - r_ref_unif["beta_q_adv_over_qfs"])
        c257_tr = r_se_257["beta_q_diff_over_qfs"] / (qc / invb_257 - r_se_257["beta_q_adv_over_qfs"])
        c287_tr = r_se_287["beta_q_diff_over_qfs"] / (qc / invb_287 - r_se_287["beta_q_adv_over_qfs"])
        c257_fa = r_se_257["beta_q_diff_over_qfs"] / (qc - r_se_257["beta_q_adv_over_qfs"])
        c287_fa = r_se_287["beta_q_diff_over_qfs"] / (qc - r_se_287["beta_q_adv_over_qfs"])
        thresh_rows.append({
            "q_crit_beta": float(qc),
            "n_hwi_active_90_trough": n_act_tr, "n_hwi_quenched_90_trough": 90 - n_act_tr,
            "n_hwi_active_90_fluxavg": n_act_fa, "n_hwi_quenched_90_fluxavg": 90 - n_act_fa,
            "cB_ratio_sin2_R2.57_to_unif_trough": float(c257_tr / c1),
            "cB_ratio_sin4_R2.87_to_unif_trough": float(c287_tr / c1),
            "cB_ratio_sin2_R2.57_to_unif_fluxavg": float(c257_fa / c1),
            "cB_ratio_sin4_R2.87_to_unif_fluxavg": float(c287_fa / c1),
        })
        print(f"  q_crit*={qc:.3f}: [trough] active={n_act_tr}/90 (quenched {90-n_act_tr}/90) cB_rat={c257_tr/c1:.4f}/{c287_tr/c1:.4f} | "
              f"[flux_avg] active={n_act_fa}/90 cB_rat={c257_fa/c1:.4f}/{c287_fa/c1:.4f}")
    out["threshold_sensitivity"] = thresh_rows

    # ------------------------------------------------------------------
    # 4. Angular convergence (QL + Mirror, collisionless, kmax=15 and inf)
    # ------------------------------------------------------------------
    print("\n=== Exp 5b-4: QL + Mirror angular convergence (collisionless) ===")
    conv = []
    for shape, R, km in [("sin2", 1.2, None), ("sin2", 2.57, 15.0), ("secular_trough", 2.87, 15.0), ("secular_trough", 2.87, None)]:
        for Ny, Nh, Ns in [(48, 32, 64), (64, 64, 96), (64, 96, 128), (96, 128, 128), (96, 192, 160)]:
            r = solve_ce_2d(OperatorConfig(
                Ny=Ny, Nxi_half=Nh, Ns=Ns, R_mirror=R, mirror_shape=shape,
                Z=1.0, beta_e=100.0, Lambda_c=100.0, hwi_mode="QL", eta_HWI=0.16,
                include_Coulomb=False, kmax_hwi=km,
            ))
            conv.append({"shape": shape, "R": R, "kmax_hwi": km, "Ny": Ny, "Nxi_half": Nh, "Ns": Ns,
                         "bq_QL": r["beta_q_over_qfs"], "bq_adv": r["beta_q_adv_over_qfs"],
                         "rel_res": r["rel_residual"]})
            if Nh in (32, 128, 192):
                print(f"  {shape} R={R} km={km} ({Ny},{Nh:3d},{Ns:3d}): b*q={r['beta_q_over_qfs']:.5f} res={r['rel_residual']:.1e}")
    out["mirror_ql_convergence"] = conv

    # ------------------------------------------------------------------
    # 5. n=0 denominator floor sensitivity audit (R=1.0 vs R=2.57, Lambda_c=1)
    # ------------------------------------------------------------------
    print("\n=== Exp 5b-5: QL n=0 denom floor audit (R=1.0 vs R=2.57) ===")
    orig_hwi = cos.nu_hat_hwi
    floor_audit = []
    for R, shape in [(1.0, "sin2"), (2.57, "sin2")]:
        for dfloor in [1e-2, 1e-3, 1e-4, 1e-5]:
            def _hwi_df(y, xi, beta_e, mode="QL", alpha_w=0.23, eta_HWI=0.16, c_B=1.0, broad_factor=1.0, kmax_hwi=None, cold_dispersion=False):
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
                Ny=64, Nxi_half=96, Ns=96 if R > 1 else 1, R_mirror=R, mirror_shape=shape,
                Z=1.0, beta_e=100.0, Lambda_c=1.0, hwi_mode="QL", eta_HWI=0.16,
            ))
            floor_audit.append({"R": R, "dfloor": dfloor, "bq_QL": r["beta_q_over_qfs"], "bq_adv": r["beta_q_adv_over_qfs"]})
            print(f"  R={R:.2f} dfloor={dfloor:.0e}: b*q_QL={r['beta_q_over_qfs']:.5f}")
    cos.nu_hat_hwi = orig_hwi
    out["n0_floor_audit"] = floor_audit

    # ------------------------------------------------------------------
    # 6. Imposed-amplitude (c_B=1) separable closure summary on all 180 Exp 5 rows
    # ------------------------------------------------------------------
    print("\n=== Exp 5b-6: Imposed-amplitude (c_B=1) closure S_imp on all 180 Exp 5 rows ===")
    imp_rows = []
    for x in e5["rows"]:
        S_D = SD_map[x["mirror"]]
        w_wave = (1.0 / x["S_HWI"] - 1.0) + (1.0 / x["S_FH"] - 1.0) + (1.0 / x["S_LR_rel"] - 1.0) * (S_D / x["S_mir"])
        S_mir_eff = (x["S_mir"] + w_wave * S_D) / (1.0 + w_wave)
        S_imp = S_mir_eff / (1.0 + w_wave)
        imp_rows.append({
            **{k: x[k] for k in ["mirror", "Lambda_c", "hwi_mode", "Q", "alpha_LR", "S_joint", "S_mult", "S_matt", "ratio_joint_to_mult", "ratio_joint_to_matt"]},
            "S_imp": S_imp,
            "ratio_joint_to_imp": x["S_joint"] / S_imp,
        })
    se_imp = [r["ratio_joint_to_imp"] for r in imp_rows if r["hwi_mode"] == "SE"]
    ql_imp = [r["ratio_joint_to_imp"] for r in imp_rows if r["hwi_mode"] == "QL"]
    se_nolr = [r["ratio_joint_to_imp"] for r in imp_rows if r["hwi_mode"] == "SE" and r["alpha_LR"] == 0.0]
    ql_nolr = [r["ratio_joint_to_imp"] for r in imp_rows if r["hwi_mode"] == "QL" and r["alpha_LR"] == 0.0]
    out["closure_summary"] = {
        "amplitude_mode": "imposed_cB_1_not_saturated",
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
        "SE_all_median_imp": float(np.median(se_imp)),
        "QL_all_median_imp": float(np.median(ql_imp)),
        "SE_noLR_median_imp": float(np.median(se_nolr)),
        "QL_noLR_median_imp": float(np.median(ql_nolr)),
    }
    print(f"  Imposed-amplitude SE RMS: mult={out['closure_summary']['SE_rms_factor_mult']:.2f}x, "
          f"matt={out['closure_summary']['SE_rms_factor_matt']:.2f}x, imp={out['closure_summary']['SE_rms_factor_imp']:.3f}x")
    out["improved_closure_sample"] = [
        r for r in imp_rows if r["mirror"] == "secular" and r["Lambda_c"] == 1.0 and r["Q"] in (0.0, 0.9) and r["alpha_LR"] in (0.0, 0.5)
    ]

    # ------------------------------------------------------------------
    # 7. Direct H-theorem / negative-definiteness check
    # ------------------------------------------------------------------
    print("\n=== Exp 5b-7: H-theorem / negative-definiteness check ===")
    Ny, Nh, Ns = 32, 24, 48
    y, ye, yv = make_y_grid(Ny, 6.5, 1.5)
    R = 2.87; xi_c = np.sqrt(1.0 - 1.0 / R)
    xi, ep, dxi = make_passing_xi_grid(Nh, xi_c, 1.5)
    bs = mirror_profile((np.arange(Ns) + 0.5) / Ns, R, "secular_trough")
    E_mat = build_energy_operator(y, ye, yv)
    WE = yv[:, None] * E_mat
    WE_sym = 0.5 * (WE + WE.T)
    max_eig_WE = float(np.max(np.linalg.eigvalsh(WE_sym)))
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

    # ------------------------------------------------------------------
    # 8. Matrix-free exact Gauss-Legendre quadrature cross-verification
    # ------------------------------------------------------------------
    print("\n=== Exp 5b-8: Matrix-free Gauss-Legendre analytical quadrature check ===")
    out["gl_quadrature_verification"] = run_gl_quadrature_verification(
        out["kmax_cutoff_audit"], out["cold_dispersion_audit"], out["self_consistent_mirror_sweep"]
    )
    for r in out["gl_quadrature_verification"]["rows"]:
        extra = ""
        if "GL_cB_sat_SE_trough" in r:
            extra = (f" | cB_SE(tr) diff={r['rel_diff_cB_SE_trough']:+.2e}, "
                     f"cB_QL(tr) diff={r['rel_diff_cB_QL_trough']:+.2e}")
        print(f"  {r['shape']:14s} R={r['R']:.2f} {r['tag']:9s}: QL/SE GL={r['GL_QL_over_SE']:.4f} vs PDE={r['PDE_QL_over_SE']:.4f} ({r['rel_diff_QL_over_SE']:+.2e}){extra}")

    cos.nu_hat_firehose_shape = _orig_fh
    path = os.path.join(OUT_DIR, "exp5b_mirror_gap.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=2)
    print(f"\nExp 5b COMPLETE in {time.time()-t0:.1f}s -> {path}")


if __name__ == "__main__":
    main()
