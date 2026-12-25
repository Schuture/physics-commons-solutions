#!/usr/bin/env python3
"""Analytical checks, exact integrable-QFT benchmarks, and MC data analysis for PC-006800."""
import json
import math
import os
import numpy as np


def verify_theorem1():
    """Verify the exact dual-certificate cluster stability inequalities for Gas 1 and Gas 2."""
    print("=== THEOREM 1: Exact Dual-Certificate Cluster Stability ===")
    # Gas 1: q1 = +3 q0, q2 = -2 q0, beta*q0^2 = 3/5
    g1 = 3.0 / 5.0
    q1_1, q2_1 = 3.0, -2.0
    min_bad_1 = 1e9
    min_lin_gap_1 = 1e9
    for m1 in range(61):
        for m2 in range(61):
            if m1 == 0 and m2 == 0:
                continue
            Q = m1 * q1_1 + m2 * q2_1
            delta = 2 * (m1 + m2 - 1) + 0.5 * g1 * (Q * Q - m1 * q1_1**2 - m2 * q2_1**2)
            dtilde = delta + 1.6 * m1
            mp, mm = m1, m2 - m1
            dtilde_closed = 1.7 * mp + 0.8 * mm - 2.0 + 0.3 * (mp - 2 * mm) ** 2
            assert abs(dtilde - dtilde_closed) < 1e-11, (m1, m2, dtilde, dtilde_closed)
            if (m1, m2) in ((1, 1), (0, 1)):
                assert abs(dtilde) < 1e-12
            else:
                min_bad_1 = min(min_bad_1, dtilde)
                lb = max(0.8, 0.4 * (m1 + m2) - 2.0)
                min_lin_gap_1 = min(min_lin_gap_1, dtilde - lb)
    print(f"Gas 1 verified on 0<=m1,m2<=60: min bad dtilde = {min_bad_1:.6f} (expect 0.8), min(dtilde - lb) = {min_lin_gap_1:.6f}")

    # Gas 2: q1 = -q0, q2 = +2 q0, beta*q0^2 = 5/3
    g2 = 5.0 / 3.0
    q1_2, q2_2 = -1.0, 2.0
    min_bad_2 = 1e9
    min_lin_gap_2 = 1e9
    for m1 in range(61):
        for m2 in range(61):
            if m1 == 0 and m2 == 0:
                continue
            Q = m1 * q1_2 + m2 * q2_2
            delta = 2 * (m1 + m2 - 1) + 0.5 * g2 * (Q * Q - m1 * q1_2**2 - m2 * q2_2**2)
            dtilde = delta + (4.0 / 3.0) * m2
            mp, mm = m2, m1 - m2
            dtilde_closed = (7.0 / 6.0) * (mp + mm) - 2.0 + (5.0 / 6.0) * (mp - mm) ** 2
            assert abs(dtilde - dtilde_closed) < 1e-11, (m1, m2, dtilde, dtilde_closed)
            if (m1, m2) in ((1, 0), (1, 1)):
                assert abs(dtilde) < 1e-12
            else:
                min_bad_2 = min(min_bad_2, dtilde)
                lb = max(1.0 / 3.0, (7.0 / 6.0) * (mp + mm) - 2.0)
                min_lin_gap_2 = min(min_lin_gap_2, dtilde - lb)
    print(f"Gas 2 verified on 0<=m1,m2<=60: min bad dtilde = {min_bad_2:.6f} (expect 0.333333), min(dtilde - lb) = {min_lin_gap_2:.6f}")

    # Macroscopic crystal exponent per primitive neutral unit
    cryst_1 = 2 * (2 + 3) - 0.5 * g1 * (2 * 9 + 3 * 4)
    cryst_2 = 2 * (2 + 1) - 0.5 * g2 * (2 * 1 + 1 * 4)
    print(f"Macroscopic neutral crystal exponent per unit cell: Gas 1 = {cryst_1:.4f} (vs pair opt -3.2000), Gas 2 = {cryst_2:.4f} (vs pair opt -1.3333)")

    # Sub-pair radial distribution moments (alpha0 = beta |q1 q2|)
    for name, alpha0 in [("Gas 1", 18.0 / 5.0), ("Gas 2", 10.0 / 3.0)]:
        mean_sa = (alpha0 - 2.0) / (alpha0 - 3.0)
        p_lt2 = 1.0 - 2.0 ** (2.0 - alpha0)
        p_lt4 = 1.0 - 4.0 ** (2.0 - alpha0)
        p_lt10 = 1.0 - 10.0 ** (2.0 - alpha0)
        mean_log_sa = 1.0 / (alpha0 - 2.0)
        print(f"{name} pair law (alpha0={alpha0:.6f}): <s/a>={mean_sa:.4f}, P(s<2a)={p_lt2:.5f}, P(s<4a)={p_lt4:.5f}, P(s<10a)={p_lt10:.5f}, <ln(s/a)>={mean_log_sa:.4f}")


def verify_exact_qft_params():
    """Compute exact integrable-QFT continuum parameters for the effective plasmas."""
    print("\n=== EXACT EFFECTIVE CONTINUUM PLASMA PARAMETERS ===")
    # Gas 1 effective: (+q0, -2q0) ratio 2:1, n_eff = 3n/5, Samaj (2003) cond-mat/0210018 Q=2, beta_S = 4*beta*q0^2 = 12/5
    beta_S = 12.0 / 5.0
    xi_cBD = beta_S / (8.0 - beta_S)
    kD_eff1_sq = 2 * math.pi * (0.4 * 0.6 + 0.2 * 2.4)  # in units of n
    kD_bare1_sq = 2 * math.pi * (0.4 * 5.4 + 0.6 * 2.4)
    # Samaj (2003) Eq. (4.11)-(4.12): kappa = sqrt(pi * beta_S * n_eff) = sqrt(pi * 2.4 * 0.6 * n) = sqrt(1.44 pi n) = kD_eff1!
    assert abs(math.pi * beta_S * 0.6 - kD_eff1_sq) < 1e-12
    m_over_kD1 = math.sqrt((2 * math.sqrt(3) / (math.pi * xi_cBD)) * math.sin(math.pi * xi_cBD / 3) * math.sin(math.pi * (1 + xi_cBD) / 3))
    m1_over_sqrtn = math.sqrt(kD_eff1_sq) * m_over_kD1
    P1_over_n = 0.6 * (1.0 - beta_S / 8.0)
    print(f"Gas 1 eff (cBD, beta_S={beta_S:.3f}, xi={xi_cBD:.6f}): kD_eff^2/n={kD_eff1_sq:.5f} (bare {kD_bare1_sq:.5f}, ratio 1/5), m/kD={m_over_kD1:.6f}, xi_corr*sqrt(n)={1/m1_over_sqrtn:.5f}, P/n={P1_over_n:.5f}")
    # Also note N * eps1_inv in DH: 2/(kD^2 R^2) * N = 8*pi / (kD^2/n)
    print(f"  Gas 1 eff DH: N*eps1_inv -> {8*math.pi/kD_eff1_sq:.5f} (bare DH: {8*math.pi/kD_bare1_sq:.5f})")
    # Check Gaffnian quasihole test charge Q2/2 = +3/2 q0 against Gas 1 species
    print(f"  Quasihole (+Q2/2 = +1.5 q0): beta*q_qh*q_2 = {1.5*(-2)*0.6:.3f} (>-2, no collapse), beta*q_qh*q_eff+ = {1.5*1*0.6:.3f}")

    # Gas 2 effective: (+q0, -q0) ratio 1:1, n_eff = 2n/3, symmetric 2D TCP (Samaj-Travenec 2000) beta_eff = 5/3
    beta_eff2 = 5.0 / 3.0
    xi_SG = beta_eff2 / (4.0 - beta_eff2)
    kD_eff2_sq = 2 * math.pi * (2.0 / 3.0) * beta_eff2
    kD_bare2_sq = 2 * math.pi * ((2.0 / 3.0) * (5.0 / 3.0) + (1.0 / 3.0) * (20.0 / 3.0))
    P2_over_neff = 1.0 - beta_eff2 / 4.0
    m2_over_sqrtn = math.sqrt(8.0 * P2_over_neff * math.sin(math.pi * xi_SG) * (2.0 / 3.0))
    print(f"Gas 2 eff (SG, beta_eff={beta_eff2:.6f}, xi={xi_SG:.6f}): kD_eff^2/n={kD_eff2_sq:.5f} (bare {kD_bare2_sq:.5f}, ratio 1/3), m1/kD={m2_over_sqrtn/math.sqrt(kD_eff2_sq):.6f}, xi_corr*sqrt(n)={1/m2_over_sqrtn:.5f}, P/n={P2_over_neff*2/3:.5f}")
    print(f"  Gas 2 eff DH: N*eps1_inv -> {8*math.pi/kD_eff2_sq:.5f} (bare DH: {8*math.pi/kD_bare2_sq:.5f})")

    # Check exact cBD free energy / internal energy derivative at beta_S = 12/5? (Note: we only quote mass gap and pressure checked directly against dodd.tex Eqs. 3.6, 3.7, 4.12!)
    # Check Euclidean cascade remark for M(5,3) and M(p,p-1)
    print("\n=== Euclidean Pairing Cascade Check ===")
    for label, r, s, gamma in [
        ("Gaffnian Gas 1", 3, 2, 3.0 / 5.0),
        ("Gaffnian Gas 2", 2, 1, 5.0 / 3.0),
        ("M(6,5) p=6", 3, 2, 6.0 / 5.0),
        ("Q=2 at beta_S=6.67", 2, 1, 5.0 / 3.0),
        ("Q=2 at beta_S=10", 2, 1, 2.5),
        ("Q=2 at beta_S=17", 2, 1, 4.25),
        ("(3,2) at gamma=4.5", 3, 2, 4.5),
    ]:
        a, b = r, s  # charges (+a, -b), counts (b, a)
        steps = []
        while a != b and gamma * a * b > 2.0:
            if a > b:
                a -= b
            else:
                b -= a
            steps.append((a, b))
        final_gamma = gamma * a * b
        status = "insulating (final neutral)" if (a == b and final_gamma >= 4.0) else "conducting"
        print(f"  {label}: ({r},-{s}) gamma={gamma:.3f} -> steps={steps}, final=({a},-{b}) gamma*ab={final_gamma:.3f} => {status}")


def analyze_data():
    d = "submission/PC-006800/data"
    if not os.path.isdir(d):
        return
    print("\n=== PARSING PRODUCTION MC DATA ===")
    for fn in ["benchmarks.jsonl", "density_scan.jsonl", "fss.jsonl", "effective_compare.jsonl", "torus_ewald.jsonl"]:
        p = os.path.join(d, fn)
        if not os.path.exists(p):
            continue
        rows = [json.loads(line) for line in open(p) if line.strip().startswith("{")]
        print(f"\n--- {fn} ({len(rows)} rows) ---")
        if fn == "benchmarks.jsonl":
            dh_exact = [l * (l + 1) / (l * (l + 1) + 5.0) for l in range(1, 7)]
            print("  DH exact:", [round(x, 5) for x in dh_exact])
            for r in rows:
                print(f"  gas={r['gas']:3s} N={r['N']:3d} na2={r['na2']:.5g} c1={r.get('c1',0):.3f} init={r['init']} reb={r['rebind']} "
                      f"eps1={r['eps1']:.4f}±{r['eps1_err']:.4f} eps3={r['eps3']:.4f}±{r['eps3_err']:.4f} eps6={r['eps6']:.4f}±{r['eps6_err']:.4f} "
                      f"e/N={r['e_per_n']:.4f}±{r['e_per_n_err']:.4f} t4a={r['f_tri_4a']:.4f}")
        elif fn == "density_scan.jsonl":
            for gas in ["1", "2"]:
                print(f"  [Gas {gas}]")
                for r in [x for x in rows if x["gas"] == gas]:
                    print(f"    na2={r['na2']:8.2g} eta={r['eta']:8.2g} eps1={r['eps1']:+.4f}±{r['eps1_err']:.4f} "
                          f"eps2={r['eps2']:+.4f}±{r['eps2_err']:.4f} eps3={r['eps3']:+.4f}±{r['eps3_err']:.4f} "
                          f"eps6={r['eps6']:+.4f}±{r['eps6_err']:.4f} snn1={r['snn1']:.2f} "
                          f"nn/a={r['mean_nn_a']:.3f} <2a={r['f_lt2a']:.4f} <4a={r['f_lt4a']:.4f} tri4a={r['f_tri_4a']:.4f} e/N={r['e_per_n']:.4f}")
        elif fn == "fss.jsonl":
            for gas in ["1", "2"]:
                for na2 in sorted({x["na2"] for x in rows if x["gas"] == gas}):
                    sub = sorted([x for x in rows if x["gas"] == gas and x["na2"] == na2], key=lambda x: x["N"])
                    print(f"  [Gas {gas}, na2={na2:g}]")
                    for r in sub:
                        print(f"    N={r['N']:3d} eps1={r['eps1']:+.4f}±{r['eps1_err']:.4f} (N*e1={r['N']*r['eps1']:+.2f}±{r['N']*r['eps1_err']:.2f}) "
                              f"eps3={r['eps3']:+.4f}±{r['eps3_err']:.4f} (N*e3={r['N']*r['eps3']:+.1f}) "
                              f"eps6={r['eps6']:+.4f}±{r['eps6_err']:.4f} snn1={r['snn1']:.2f} tri4a={r['f_tri_4a']:.4f} ac1={r['ac1_block']:+.2f}")
        elif fn == "effective_compare.jsonl":
            for r in rows:
                print(f"  gas={r['gas']:4s} N1={r['N1']:3d} N2={r['N2']:3d} N={r['N']:3d} na2={r['na2']:.1e} "
                      f"eps1={r['eps1']:+.4f}±{r['eps1_err']:.4f} eps2={r['eps2']:+.4f}±{r['eps2_err']:.4f} "
                      f"eps3={r['eps3']:+.4f}±{r['eps3_err']:.4f} eps6={r['eps6']:+.4f}±{r['eps6_err']:.4f} e/N={r['e_per_n']:.4f}±{r['e_per_n_err']:.4f}")
        elif fn == "torus_ewald.jsonl":
            for r in rows:
                print(f"  gas={r['gas']:4s} N={r['N']:3d} na2={r['na2']:.5g} "
                      f"eps10={r['eps_10']:+.4f}±{r['eps_10_err']:.4f} eps11={r['eps_11']:+.4f}±{r['eps_11_err']:.4f} "
                      f"eps20={r['eps_20']:+.4f}±{r['eps_20_err']:.4f} <4a={r['f_lt4a']:.4f}")


if __name__ == "__main__":
    verify_theorem1()
    verify_exact_qft_params()
    if "--analyze" in os.sys.argv:
        analyze_data()
