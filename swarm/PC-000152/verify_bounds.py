#!/usr/bin/env python3
"""
Fast (~5s) standalone independent verification & certificate checker for PC-000152.

Verifies offline on a single CPU core:
  1. Symbolic SymPy proofs (Theorem 1 Eqs. 1.1-1.8 & 1.12a Schur complement,
     Z_5^R-nMSSM Eqs. 1.13-1.14 & xi_S=0 bound, radiative PQ Eqs. 1.16-1.17).
  2. 1-loop & 2-loop RGE algebraic invariants (xi traces, M_a/g_a^2, all four
     Jack-Jones-North derivative identities, nMSSM tadpoles, 31-ODE batch match).
  3. 1-loop Coleman-Weinberg tadpoles (Sigma_u^u, Sigma_d^d, Sigma_S^S) via
     complex-step differentiation of V_CW and split-stop threshold continuity.
  4. All archived JSON certification datasets (2,795 + 1,707 + 1,363 MC vacua,
     48 certified 2-loop optima Eq. 1.12a/b audit, 5 sequestered max-lambda points,
     12 PQ Euler-scaling benchmarks, 16 Z_5^R-nMSSM optima).
  5. Cross-file consistency across README.md, ISSUE.md, solution.md, result.json,
     and RESPONSE.md against data/*.json.

Usage:
  PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -W always verify_bounds.py
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import cmath
import json
import math
import time
from pathlib import Path
import numpy as np
import sympy as sp

import analytical_theorem as at
import rge_2loop as rge
import global_certification as gc
import model_comparison as mc_mod

HERE = Path(__file__).resolve().parent


def check_symbolic_proofs():
    res_z3 = at.symbolic_z3_nmssm()
    res_z5 = at.symbolic_z5r_nmssm()
    res_pq = at.symbolic_radiative_pq()
    assert all(res_z3["identities_verified"].values())
    assert all(res_z5["identities_verified"].values())
    assert all(res_pq["identities_verified"].values())
    # Independent check of Eq. (1.16)
    cX, cY, af, z, xh, yh = sp.symbols("c_X c_Y a_f z x_h y_h", real=True)
    Vhat = cX * xh**2 + cY * yh**2 - 2 * af * xh**3 * yh + 9 * xh**4 * yh**2 + xh**6
    yh_sol = sp.solve(sp.diff(Vhat, yh), yh)[0]
    dx_num = sp.expand(sp.numer(sp.together(sp.diff(Vhat, xh).subs(yh, yh_sol) / (2 * xh))).subs(xh**4, z))
    eq116 = 243 * z**3 + (81 * cX + 54 * cY - 9 * af**2) * z**2 + (18 * cX * cY + 3 * cY**2 - 3 * af**2 * cY) * z + cX * cY**2
    assert sp.simplify(dx_num - eq116) == 0
    print("  [PASS] 1. Symbolic SymPy proofs (Z3-NMSSM, Schur Eq. 1.12a, Z5^R-nMSSM, Radiative PQ)")


def check_rge_identities():
    cons = rge.verify_rge_consistency()
    assert cons["err_1loop_xi_invariance"] < 1e-14
    assert cons["err_2loop_universal_xi"] < 1e-12
    assert cons["err_1loop_gaugino_ratio"] < 1e-14
    assert cons["max_jjn_yukawa_trilinear_err_1and2loop"] < 1e-13

    h_cs = 1e-20
    # Gauge-trilinear, gaugino-gauge-Yukawa, scalar soft-mass, and tadpole JJN identities
    y = np.zeros(31)
    y[0:8] = [0.21, 0.43, 0.88, 0.72, 0.19, 0.07, 0.31, 0.22]
    y[8:11] = [500.0, 900.0, 1700.0]
    y[29:31] = [1.0e5, 0.0]
    for loops in (1, 2):
        dy = rge.rge_full_rhs(0.0, y, loops=loops, include_tadpoles=True)
        # Gauge-trilinear (A=0)
        bA = np.zeros(5)
        for a in range(3):
            yc = y[0:8].astype(complex)
            yc[a] *= (1.0 + 1j * h_cs)
            fc = rge.rge_couplings_rhs(0.0, yc, loops=loops)
            for J in range(5):
                bA[J] -= y[8 + a] * (fc[3 + J] / yc[3 + J]).imag / h_cs
        assert np.max(np.abs(dy[11:16] - bA) / np.maximum(np.abs(bA), 1e-12)) < 1e-14

        # Gaugino-gauge-Yukawa & tadpoles (nonzero A)
        y2 = y.copy()
        y2[11:16] = [-1200.0, -900.0, -600.0, 800.0, -450.0]
        dy2 = rge.rge_full_rhs(0.0, y2, loops=loops, include_tadpoles=True)
        bM = np.zeros(3)
        for b in range(3):
            yc = y2[0:8].astype(complex)
            yc[b] *= (1.0 + 1j * h_cs)
            fc = rge.rge_couplings_rhs(0.0, yc, loops=loops)
            for a in range(3):
                bM[a] += y2[8 + b] * (fc[a] / yc[a]).imag / h_cs
        for I in range(5):
            yc = y2[0:8].astype(complex)
            yc[3 + I] *= (1.0 + 1j * h_cs)
            fc = rge.rge_couplings_rhs(0.0, yc, loops=loops)
            for a in range(3):
                bM[a] -= y2[11 + I] * (fc[a] / yc[a]).imag / h_cs
        assert np.max(np.abs(dy2[8:11] - bM) / np.abs(dy2[8:11])) < 1e-14
        assert abs(dy2[29] - (1.0 / 6.0) * (dy2[7] / y2[7]) * y2[29]) / abs(dy2[29]) < 1e-14
        assert abs(dy2[30] - (1.0 / 3.0) * dy2[15] * y2[29]) / abs(dy2[30]) < 1e-14

        # Yukawa/singlet soft-mass JJN identity (g=A=0, all m_j^2=1)
        ym = np.zeros(29)
        ym[3:8] = [0.85, 0.23, 0.11, 0.37, 0.29]
        ym[16:29] = 1.0
        dym = rge.rge_full_rhs(0.0, ym, loops=loops)
        op_b = np.zeros(5)
        for I in range(5):
            yc = ym[0:8].astype(complex)
            yc[3 + I] *= (1.0 + 1j * h_cs)
            fc = rge.rge_couplings_rhs(0.0, yc, loops=loops)
            for J in range(5):
                op_b[J] += (fc[3 + J] / yc[3 + J]).imag / h_cs
        dm_sums = np.array([
            dym[16] + dym[17] + dym[26],
            dym[16] + dym[18] + dym[27],
            dym[19] + dym[20] + dym[27],
            dym[26] + dym[27] + dym[28],
            3.0 * dym[28],
        ])
        assert np.max(np.abs(dm_sums - 3.0 * op_b) / np.abs(3.0 * op_b)) < 1e-14

    # 31-ODE batch exactness
    c_uv = np.array([0.45, 0.50, 0.48, 0.40, 0.15, 0.08, 0.35, 0.25])
    M_uv = np.array([800.0, 950.0, 1200.0])
    A_uv = np.array([-1800.0, -1400.0, -900.0, 700.0, -350.0])
    m2_uv = np.linspace(1.5e6, 8.5e6, 13)
    tad_uv = np.array([2.5e5, -4.0e9])
    y_s = rge.run_uv_to_ew(c_uv, M_uv, A_uv, m2_uv, 3000.0, 2.0e16, loops=2, rtol=1e-10, atol=1e-12, tadpoles_uv=tad_uv)
    col = np.concatenate([M_uv, A_uv, m2_uv, tad_uv])[:, None]
    c_b, s_b = rge.run_uv_to_ew_batch(c_uv, col, 3000.0, 2.0e16, loops=2, rtol=1e-10, atol=1e-12, include_tadpoles=True)
    y_b = np.concatenate([c_b, s_b[:, 0]])
    assert np.max(np.abs(y_s - y_b) / np.maximum(np.abs(y_s), 1.0)) < 1e-12
    print("  [PASS] 2. 1-loop & 2-loop RGE identities (JJN scalar/gaugino/trilinear, tadpoles, 31-ODE batch)")


def check_cw_tadpoles_and_threshold():
    lam, kap, tanb, mu = 0.52, 0.21, 7.5, 220.0
    mQ3, mU3, mD3 = 3400.0, 2300.0, 3100.0
    At, Ab = -4100.0, -2800.0
    Q_susy = math.sqrt(mQ3 * mU3)
    spec = gc.evaluate_nmssm_spectrum_and_tadpoles(
        lam, kap, tanb, mu, 950.0, -180.0, mQ3, mU3, mD3, At, Ab, 550.0, 1050.0, 3000.0, Q_susy=Q_susy
    )
    g1sq, g2sq, _, ht2, hb2, _ = spec["cQ"][0:6]
    Q2 = Q_susy**2

    def V_cw_c(vu, vd, s):
        mu_v = lam * s
        mt2, mb2 = ht2 * vu**2, hb2 * vd**2
        D_tR = -(vu**2 - vd**2) * (g1sq / 3.0)
        D_tL = (vu**2 - vd**2) * (g1sq / 12.0 - g2sq / 4.0)
        Dt = cmath.sqrt(((mQ3**2 + D_tL) - (mU3**2 + D_tR)) ** 2 + 4 * ht2 * (At * vu - mu_v * vd) ** 2)
        tr_t = mQ3**2 + mU3**2 + 2 * mt2 + D_tR + D_tL
        D_bR = (vu**2 - vd**2) * (g1sq / 6.0)
        D_bL = (vu**2 - vd**2) * (g1sq / 12.0 + g2sq / 4.0)
        Db = cmath.sqrt(((mQ3**2 + D_bL) - (mD3**2 + D_bR)) ** 2 + 4 * hb2 * (Ab * vd - mu_v * vu) ** 2)
        tr_b = mQ3**2 + mD3**2 + 2 * mb2 + D_bR + D_bL

        def g_cw(m2):
            return m2**2 * (cmath.log(m2 / Q2) - 1.5)
        return (1.0 / (64.0 * math.pi**2)) * (
            6.0 * (g_cw(0.5 * (tr_t - Dt)) + g_cw(0.5 * (tr_t + Dt)) + g_cw(0.5 * (tr_b - Db)) + g_cw(0.5 * (tr_b + Db)))
            - 12.0 * (g_cw(mt2) + g_cw(mb2))
        )

    vu0, vd0, s0 = spec["vu"], spec["vd"], spec["s"]
    h = 1e-20
    Suu_cs = V_cw_c(vu0 + 1j * h, vd0, s0).imag / h / (2 * vu0)
    Sdd_cs = V_cw_c(vu0, vd0 + 1j * h, s0).imag / h / (2 * vd0)
    SSS_cs = V_cw_c(vu0, vd0, s0 + 1j * h).imag / h / (2 * s0)
    assert abs(spec["Sigma_uu"] - Suu_cs) / abs(Suu_cs) < 1e-13
    assert abs(spec["Sigma_dd"] - Sdd_cs) / abs(Sdd_cs) < 1e-13
    assert abs(spec["Sigma_SS"] - SSS_cs) / abs(SSS_cs) < 1e-13

    Q = 3000.0
    mh_lo = math.sqrt(gc.eft_resummed_mh0_sq(Q, 10.0, 0.0, 2.0, Q * math.sqrt(1.0009), Q / math.sqrt(1.0009)))
    mh_hi = math.sqrt(gc.eft_resummed_mh0_sq(Q, 10.0, 0.0, 2.0, Q * math.sqrt(1.0011), Q / math.sqrt(1.0011)))
    assert abs(mh_hi - mh_lo) < 1e-5
    print("  [PASS] 3. Complex-step 1-loop CW tadpoles (<1e-13) & split-stop EFT continuity (<1e-5 GeV)")


def check_archived_data_and_consistency():
    d_at = json.loads((HERE / "data" / "analytical_theorem.json").read_text())
    d_gc = json.loads((HERE / "data" / "global_certification.json").read_text())
    d_mc = json.loads((HERE / "data" / "model_comparison.json").read_text())

    # Module 1 bounds
    assert d_at["monte_carlo_bound_verification"]["violations_upper_mS2_bound"] == 0
    assert d_at["monte_carlo_bound_verification"]["violations_lower_mS2_bound"] == 0
    assert d_at["monte_carlo_bound_verification"]["violations_MSS_upper_bound"] == 0
    assert d_at["monte_carlo_bound_verification"]["violations_sens_vs_qmax2_bound"] == 0
    assert d_at["small_kappa_corner_bound_verification"]["violations_eq_1_12a"] == 0
    assert d_at["z5r_nmssm_xiS0_bound_verification"]["violations_exact_quadratic_bound"] == 0

    # Module 3 Eq. (1.12a/b) audit & constraints
    aud = d_gc["direct_singlet_bound_1_12_audit"]
    assert aud["n_optima_checked"] == 48
    assert aud["violations_eq_1_12a_weak_scale"] == 0
    assert aud["violations_eq_1_12b_direct_rg"] == 0
    assert aud["violations_full_Delta_mu2_vs_eq_1_12b"] == 0

    for row in d_gc["sequestered_singlet_scan"]:
        bm = row["best_at_max_lambda"]
        if bm is None:
            continue
        assert bm["mS2_UV_GeV2"] == 0.0 and bm["Akap_UV_GeV"] == 0.0
        assert bm["sens_mu2_UV"]["mS_UV2"] == 0.0 and bm["sens_mu2_UV"]["Akap_UV"] == 0.0
        assert bm["rel_mHu_consistency"] < 4e-5 and bm["rel_mS_consistency"] < 4e-5
        assert bm["grad_norm"] < 1e-10
        assert 123.0 <= bm["mh_GeV"] <= 127.0 and bm["sin2_hS"] <= 0.10

    # Module 4 PQ Euler scaling & nMSSM checks
    for row in d_mc["head_to_head_comparison"]:
        ms = row["m_soft_GeV"]
        for var in ("rad_MSY", "Z24R_hySPM", "Z24R_hyCCK"):
            pq = mc_mod.solve_radiative_pq_sector(ms, mu_target=200.0, variant=var)
            s = pq["sens_mu2_PQ"]
            assert abs(2.0 * s["mX2"] + 2.0 * s["mY2"] + s["Af"] - 2.0) < 1e-13
            assert pq["sin2_h_PQ_mixing"] < 1e-16
        for mode in ("Z5R_nMSSM_generic_xiS", "Z5R_nMSSM_loop_suppressed_xiS"):
            for k in ("min_EW_opt", "min_UV_opt"):
                rec = row[mode][k]
                assert rec["mS_EW_GeV"] > 0.0
                assert rec["h_to_chi1chi1_open"] is True

    # Subset & monotonicity invariants on global_certification.json
    for r in d_gc["msoft_global_minimum_scan"]:
        assert r["unrestricted_min_EW"]["Delta_EW_3field"] <= r["small_lam_lt050_min_EW"]["Delta_EW_3field"] + 1e-12
        assert r["unrestricted_min_EW"]["Delta_EW_3field"] <= r["large_lam_ge050_min_EW"]["Delta_EW_3field"] + 1e-12
        assert r["unrestricted_min_UV"]["Delta_BG_UV_joint"] <= r["small_lam_lt050_min_UV"]["Delta_BG_UV_joint"] + 1e-12
        assert r["unrestricted_min_UV"]["Delta_BG_UV_joint"] <= r["large_lam_ge050_min_UV"]["Delta_BG_UV_joint"] + 1e-12
        if r["m_soft_GeV"] == 3000.0:
            for d in d_gc["dichotomy_curve_3TeV_mu200"]:
                assert r["unrestricted_min_EW"]["Delta_EW_3field"] <= d["min_EW_opt"]["Delta_EW_3field"] + 1e-12
                assert r["unrestricted_min_UV"]["Delta_BG_UV_joint"] <= d["min_UV_opt"]["Delta_BG_UV_joint"] + 1e-12
                if d["lambda_bin"][0] >= 0.50:
                    assert r["large_lam_ge050_min_EW"]["Delta_EW_3field"] <= d["min_EW_opt"]["Delta_EW_3field"] + 1e-12
                    assert r["large_lam_ge050_min_UV"]["Delta_BG_UV_joint"] <= d["min_UV_opt"]["Delta_BG_UV_joint"] + 1e-12
    oc = d_gc["optimization_convergence_doubling"]
    assert oc[0]["min_Delta_EW_3field"] >= oc[1]["min_Delta_EW_3field"] - 1e-12 >= oc[2]["min_Delta_EW_3field"] - 1e-12
    assert oc[0]["min_Delta_BG_UV_joint"] >= oc[1]["min_Delta_BG_UV_joint"] - 1e-12 >= oc[2]["min_Delta_BG_UV_joint"] - 1e-12
    rob = {x["config"]: x for x in d_gc["robustness_sweeps"]}
    assert rob["2-loop, mh=[123,127], L_UV=1e6"]["min_Delta_BG_UV_joint"] < rob["2-loop, mh=[123,127], L_UV=1e11"]["min_Delta_BG_UV_joint"] < rob["2-loop, mh=[123,127], L_UV=2e16 (baseline)"]["min_Delta_BG_UV_joint"]
    assert rob["2-loop, mh=[124.7,125.7], L_UV=2e16"]["min_Delta_BG_UV_joint"] >= rob["2-loop, mh=[123,127], L_UV=2e16 (baseline)"]["min_Delta_BG_UV_joint"]

    # Cross-file headline numeric consistency
    seq_lams = [f"{r['lambda_max_sequestered_viable']:.3f}" for r in d_gc["sequestered_singlet_scan"] if r["best_at_max_lambda"]]
    seq_uvs = [f"{r['best_min_Delta_BG_UV_Mz2']['Delta_BG_UV_Mz2']:.1f}" for r in d_gc["sequestered_singlet_scan"] if r["best_min_Delta_BG_UV_Mz2"]]
    assert all(float(seq_lams[i]) > float(seq_lams[i + 1]) for i in range(len(seq_lams) - 1))
    assert all(float(seq_uvs[i]) < float(seq_uvs[i + 1]) for i in range(len(seq_uvs) - 1))
    for doc_name in ("README.md", "ISSUE.md", "solution.md", "result.json", "RESPONSE.md"):
        txt = (HERE / doc_name).read_text()
        for tok in seq_lams + seq_uvs:
            assert tok in txt, f"Missing {tok} in {doc_name}"
        if doc_name != "RESPONSE.md":
            assert "c_sing" not in txt, f"Forbidden c_sing found in {doc_name}"

    print("  [PASS] 4. Archived JSON bounds/monotonicity/constraints & 5-document numeric consistency")


def main():
    t0 = time.time()
    print("Running independent verification & certificate checker for PC-000152...")
    check_symbolic_proofs()
    check_rge_identities()
    check_cw_tadpoles_and_threshold()
    check_archived_data_and_consistency()
    print(f"ALL INDEPENDENT VERIFICATION CHECKS PASSED in {time.time() - t0:.2f}s")


if __name__ == "__main__":
    main()
