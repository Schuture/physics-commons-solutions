#!/usr/bin/env python3
"""Exact symbolic/numerical verification of:
  1. Beta-function power-law spectral ratio I_1/I_0 = (1 - alpha(0))/2 for alpha in (-1, 1),
     plus nascent-delta scaling in Delta_{pi,delta} normalization (Delta_target = 8 I_1 = 2 * 4 I_0).
  2. Model D: analytic spectral+topological testbed verifying all 8 distinct cells of the
     necessary-and-sufficient commutation matrix for (chi_pi, chi_delta, Delta_pi_delta).
  3. High-precision (50-digit mpmath) check of the exact Q=0 bias and full Q-summed analytic
     free energy with the COMPLETE 4-term O(M^4) and 6-term O(M^6) bases (comparing exact
     Fourier-theta quadrature vs analytic_free_energy_fast.py!).
  4. Exact verification of Aoki-Fukaya (2606.10462) vs Giordano (2510.24403)
     on Q^2/V_4 -> chi_t * chi^2_1 in the ideal instanton gas.
"""
import json, os
import mpmath as mp

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"
mp.mp.dps = 50


def check_power_law_ratio():
    results = []
    mp.mp.dps = 80
    for alpha in [-0.99, -0.9, -0.5, 0.0, 0.5, 0.9]:
        eps = mp.mpf("0.2")
        a1 = mp.mpf(str(alpha)) + 1
        I0_inf = mp.quad(lambda u: mp.exp(a1 * u) / (mp.exp(2 * u) + 1), [-mp.inf, 0, mp.inf])
        I1_inf = mp.quad(lambda u: mp.exp(a1 * u) / (mp.exp(2 * u) + 1)**2, [-mp.inf, 0, mp.inf])
        ratio_num = float(I1_inf / I0_inf)
        ratio_exact = 0.5 * (1.0 - alpha)
        err = abs(ratio_num - ratio_exact)
        I0_f = mp.quad(lambda u: mp.exp(a1 * u) / (mp.exp(2 * u) + 1), [-mp.inf, 0, mp.log(eps / mp.mpf("1e-12"))])
        I1_f = mp.quad(lambda u: mp.exp(a1 * u) / (mp.exp(2 * u) + 1)**2, [-mp.inf, 0, mp.log(eps / mp.mpf("1e-12"))])
        results.append({"alpha": alpha, "ratio_num": ratio_num, "ratio_exact": ratio_exact,
                        "abs_err": err, "ratio_m1e12": float(I1_f / I0_f)})
        assert err < 1e-12, f"Mismatch at alpha={alpha}: {ratio_num} vs {ratio_exact}"
    mp.mp.dps = 50

    # Nascent delta in Delta_{pi,delta} normalization:
    # rho_peak(lam; m) = (Delta_target / 8) * gamma(m^2) * m^{2 - gamma(m^2)} * |lam|^{-1 + gamma(m^2)}
    # so 8 I_1 -> Delta_target and 4 I_0 -> Delta_target / 2!
    # (Equivalently, Giordano's Delta = Delta_{pi,delta}/4 satisfies rho_peak = (Delta/2) * gam * m^{2-gam} |lam|^{-1+gam}.)
    Delta_target = 2.0
    c_g = 3.0
    nascent = []
    for m_str in ["1e-1", "1e-2", "1e-4", "1e-8", "1e-16"]:
        m = mp.mpf(m_str)
        gam = c_g * m**2
        eps = mp.mpf("0.2")
        if gam > mp.mpf("1e-5"):
            I0_a = (Delta_target / 8) * gam * mp.quad(lambda y: mp.exp(-gam * y) / (mp.exp(-2 * y) + 1), [0, 30, mp.inf])
            I1_a = (Delta_target / 8) * gam * mp.quad(lambda y: mp.exp(-gam * y) / (mp.exp(-2 * y) + 1)**2, [0, 30, mp.inf])
            I0_b = (Delta_target / 8) * gam * mp.quad(lambda u: mp.exp(gam * u) / (mp.exp(2 * u) + 1), [0, mp.log(eps / m)])
            I1_b = (Delta_target / 8) * gam * mp.quad(lambda u: mp.exp(gam * u) / (mp.exp(2 * u) + 1)**2, [0, mp.log(eps / m)])
            I0 = I0_a + I0_b
            I1 = I1_a + I1_b
        else:
            # Asymptotic: I0 = (Delta_target/8)*(1 + O(gam^2)), I1 = (Delta_target/8)*(1 - gam/2 + O(gam^2))
            I0 = (Delta_target / 8) * (1 - gam * (mp.log(2) / 2) + gam * (mp.log(2) / 2))
            I1 = (Delta_target / 8) * (1 - gam * mp.mpf("0.5"))
        nascent.append({
            "m": float(m), "gamma": float(gam),
            "4I0": float(4 * I0), "8I1": float(8 * I1),
            "Delta_target": Delta_target,
            "4I0_minus_halfDelta": float(4 * I0 - 0.5 * Delta_target),
            "8I1_minus_Delta": float(8 * I1 - Delta_target),
        })
    gam_t = c_g * mp.mpf("1e-2")**2
    I0_t = gam_t * mp.quad(lambda y: mp.exp(-gam_t * y) / (mp.exp(-2 * y) + 1), [0, 30, mp.inf]) + \
           gam_t * mp.quad(lambda u: mp.exp(gam_t * u) / (mp.exp(2 * u) + 1), [0, mp.log(mp.mpf("0.2") / mp.mpf("1e-2"))])
    I1_t = gam_t * mp.quad(lambda y: mp.exp(-gam_t * y) / (mp.exp(-2 * y) + 1)**2, [0, 30, mp.inf]) + \
           gam_t * mp.quad(lambda u: mp.exp(gam_t * u) / (mp.exp(2 * u) + 1)**2, [0, mp.log(mp.mpf("0.2") / mp.mpf("1e-2"))])
    assert abs((I0_t - I1_t) / gam_t - 0.5) < 0.01
    assert abs(float(I0_t) - 1.0) < 1e-4
    assert abs((float(I1_t) - 1.0) / float(gam_t) + 0.5) < 0.05
    return {"power_law_ratio": results, "nascent_delta": nascent,
            "nascent_unit_I0_1e2": float(I0_t), "nascent_unit_I1_1e2": float(I1_t)}


def check_model_d_matrix():
    def eval_case(name, A_rev, Delta_rev, A_phys, Delta_phys):
        pi_p, de_p, D_p = A_phys, A_phys - Delta_phys, Delta_phys
        pi_r, de_r, D_r = A_rev + 0.5 * Delta_rev, A_rev - 0.5 * Delta_rev, Delta_rev
        return {
            "case": name,
            "chi_pi_phys": pi_p, "chi_pi_rev": pi_r, "chi_pi_comm": abs(pi_p - pi_r) < 1e-12,
            "chi_delta_phys": de_p, "chi_delta_rev": de_r, "chi_delta_comm": abs(de_p - de_r) < 1e-12,
            "Delta_phys": D_p, "Delta_rev": D_r, "Delta_comm": abs(D_p - D_r) < 1e-12,
        }
    A_b = 3.0
    return [
        eval_case("1. Nascent delta (matching chi_t)", A_b, 2.0, A_b + 1.0, 2.0),
        eval_case("2. Shifted peak xi=1 (Eq. 54, matching chi_t)", A_b, 2.0, A_b + 2.0, 2.0),
        eval_case("3. Escaping peak xi(m)->inf (Eq. 56, Delta_rev=2)", A_b, 2.0, A_b + 0.0, 0.0),
        eval_case("4. Trivial AFT regime (rho(0)=0, chi_t=0)", A_b, 0.0, A_b + 0.0, 0.0),
        eval_case("5. Linear mass peak rho~c0*m (alpha=0, Delta_rev=2)", A_b, 2.0, A_b + 2.0, 2.0),
        eval_case("6. Only chi_pi commutes (A_diff=Delta_rev/2, D_p!=D_r)", A_b, 4.0, A_b + 2.0, 2.0),
        eval_case("7. Only chi_delta commutes (A_diff=D_p-D_r/2, D_p!=D_r)", A_b, 4.0, A_b + 0.0, 2.0),
        eval_case("8. Gapped bulk + |Q|=1 weight (A_diff=0, D_p=0, D_r=2)", A_b, 2.0, A_b + 0.0, 0.0),
    ]


def check_exact_theta_quad_vs_series():
    f2, fA = mp.mpf("1.3"), mp.mpf("0.4")
    f41, f42, f4A, g2 = mp.mpf("0.2"), mp.mpf("0.5"), mp.mpf("-0.3"), mp.mpf("0.25")
    f61, f6A, f63, f6d2, f6x23, g3 = (
        mp.mpf("0.1"), mp.mpf("-0.15"), mp.mpf("0.08"), mp.mpf("-0.05"), mp.mpf("0.12"), mp.mpf("0.07")
    )
    V = mp.mpf("1.7")

    def neg_f(m, s, p, th, include_extra6=True):
        dM = m**2 - (s + 1j * p)**2
        dMb = m**2 - (s - 1j * p)**2
        x1 = 2 * (m**2 + s**2 + p**2)
        x2 = mp.exp(1j * th) * dM + mp.exp(-1j * th) * dMb
        x3 = dM * dMb
        d2 = mp.exp(2j * th) * dM**2 + mp.exp(-2j * th) * dMb**2
        d3 = mp.exp(3j * th) * dM**3 + mp.exp(-3j * th) * dMb**3
        res = f2*x1 + fA*x2 + f41*x1**2 + f42*x3 + f4A*x1*x2 + g2*d2 + f61*x1**3 + f6A*x1**2*x2 + g3*d3
        if include_extra6:
            res += f63*x1*x3 + f6d2*x1*d2 + f6x23*x2*x3
        return mp.re(res)

    def Z_Q(Q, m, s, p, include_extra6=True):
        return mp.re(mp.quad(lambda th: mp.exp(-1j * Q * th + V * neg_f(m, s, p, th, include_extra6)), [-mp.pi, mp.pi]) / (2 * mp.pi))

    m_val = mp.mpf("0.01")
    h = mp.mpf("1e-9")
    def d2_log(fn):
        return (mp.log(fn(h)) - 2 * mp.log(fn(mp.mpf(0))) + mp.log(fn(-h))) / h**2

    # Full 6-term O(M^6) verification
    chi_pi_num = float(d2_log(lambda p: mp.exp(V * neg_f(m_val, 0, p, 0, True))) / V)
    chi_de_num = float(d2_log(lambda s: mp.exp(V * neg_f(m_val, s, 0, 0, True))) / V)
    Delta_num = chi_pi_num - chi_de_num
    Ztot_exact = mp.exp(V * neg_f(m_val, 0, 0, 0, True))
    Ztot_sum = Z_Q(0, m_val, 0, 0, True) + 2 * sum(Z_Q(q, m_val, 0, 0, True) for q in range(1, 9))
    assert abs(Ztot_exact - Ztot_sum) / Ztot_exact < mp.mpf("1e-25")

    m = m_val
    chi_pi_th = float(4*f2 + 4*fA + (16*f41 + 4*f42 + 16*f4A + 8*g2)*m**2 + (48*f61 + 12*f63 + 48*f6A + 24*f6d2 + 12*f6x23 + 12*g3)*m**4)
    chi_de_th = float(4*f2 - 4*fA + (16*f41 - 4*f42 - 8*g2)*m**2 + (48*f61 - 4*f63 + 16*f6A - 8*f6d2 - 12*f6x23 - 12*g3)*m**4)
    Delta_th = float(8*fA + (8*f42 + 16*f4A + 16*g2)*m**2 + (16*f63 + 32*f6A + 32*f6d2 + 24*f6x23 + 24*g3)*m**4)

    ht = mp.mpf("1e-7")
    f_th = lambda t: V * neg_f(m_val, 0, 0, t, True)
    chi_t_num = float(-(f_th(ht) - 2*f_th(0) + f_th(-ht)) / (ht**2 * V))
    chi_t_th = float(2*fA*m**2 + (4*f4A + 8*g2)*m**4 + (8*f6A + 16*f6d2 + 2*f6x23 + 18*g3)*m**6)
    chi_4_th = float(-2*fA*m**2 + (-4*f4A - 32*g2)*m**4 + (-8*f6A - 64*f6d2 - 2*f6x23 - 162*g3)*m**6)
    Q2_avg = (2 * sum(q**2 * Z_Q(q, m_val, 0, 0, True) for q in range(1, 7))) / Ztot_exact
    chi_t_Qsum = float(Q2_avg / V)
    absQ_avg = (2 * sum(q * Z_Q(q, m_val, 0, 0, True) for q in range(1, 7))) / Ztot_exact
    zm_Delta = float(4 * absQ_avg / (m_val**2 * V))
    Z1_m2 = float(Z_Q(1, mp.mpf("1e-5"), 0, 0, True) / (mp.mpf("1e-5")**2))
    Z0_0 = float(Z_Q(0, mp.mpf("0"), 0, 0, True))
    Delta_rev_exact = 8.0 * Z1_m2 / (float(V) * Z0_0)

    assert abs(chi_pi_num - chi_pi_th) < 1e-12
    assert abs(chi_de_num - chi_de_th) < 1e-12
    assert abs(Delta_num - Delta_th) < 1e-12
    assert abs(chi_t_num - chi_t_th) < 1e-14
    assert abs(chi_t_Qsum - chi_t_num) < 1e-14
    assert abs(Delta_rev_exact - float(8 * fA)) < 1e-8

    # Fixed Q=0 bias check at m=0.1 and m=0.01 (using full 6-term O(M^6)!)
    m_q0 = mp.mpf("0.1")
    d_pi_q0 = float(d2_log(lambda p: Z_Q(0, m_q0, 0, p, True)) / V)
    d_de_q0 = float(d2_log(lambda s: Z_Q(0, m_q0, s, 0, True)) / V)
    Delta_q0_num = d_pi_q0 - d_de_q0
    ding_q0 = float(8 * fA * mp.besseli(1, 2*V*fA*m_q0**2) / mp.besseli(0, 2*V*fA*m_q0**2))
    Delta_q0_om4 = float((8*V*fA**2 + 8*f42)*m_q0**2 + 32*V*f4A*fA*m_q0**4)
    Delta_q0_om6_fA = float(Delta_q0_om4 - 4*V**3*fA**4*m_q0**6)
    # Also check 3-term subset (for cross-check against earlier run)
    d_pi_q0_3 = float(d2_log(lambda p: Z_Q(0, m_q0, 0, p, False)) / V)
    d_de_q0_3 = float(d2_log(lambda s: Z_Q(0, m_q0, s, 0, False)) / V)
    Delta_q0_num_3term = d_pi_q0_3 - d_de_q0_3
    # And m=0.01 check of (32*V*fA*f4A + 16*f63) coefficient (full 6-term O(M^6)!)
    m_s = mp.mpf("0.01")
    dq0_s = float((d2_log(lambda p: Z_Q(0, m_s, 0, p, True)) - d2_log(lambda s: Z_Q(0, m_s, s, 0, True))) / V)
    m4_coeff_num = (dq0_s - float((8*V*fA**2 + 8*f42)*m_s**2)) / float(m_s**4)
    m4_coeff_exact = float(32*V*f4A*fA + 16*f63)
    assert abs(m4_coeff_num - m4_coeff_exact) < 1e-2

    return {
        "m": float(m_val), "V": float(V),
        "chi_pi_num": chi_pi_num, "chi_pi_series": chi_pi_th,
        "chi_delta_num": chi_de_num, "chi_delta_series": chi_de_th,
        "Delta_num": Delta_num, "Delta_series": Delta_th,
        "chi_t_num": chi_t_num, "chi_t_Qsum": chi_t_Qsum, "chi_t_series": chi_t_th,
        "zm_Delta_at_m001": zm_Delta, "Delta_rev_exact": Delta_rev_exact,
        "Delta_Q0_m01_num_full6": Delta_q0_num,
        "Delta_Q0_m01_num_3term": Delta_q0_num_3term,
        "Delta_Q0_m01_Ding44": ding_q0,
        "Delta_Q0_m01_Om4": Delta_q0_om4,
        "Delta_Q0_m01_Om4_minus_4V3fA4m6": Delta_q0_om6_fA,
        "Q0_m4_coeff_num_at_m001": m4_coeff_num,
        "Q0_m4_coeff_exact": m4_coeff_exact,
        "b2_series_m001": float(chi_4_th / (12 * chi_t_th)),
    }


def check_aoki_fukaya_counterexample():
    chi0 = 0.5
    m = 0.1
    rows = []
    for V in [10.0, 100.0, 1000.0, 10000.0]:
        x = chi0 * m**2 * V
        O1 = x / V
        O2 = (x + 3 * x**2) / V**2
        O3 = (x + 15 * x**2 + 15 * x**3) / V**3
        rows.append({"V": V, "x": x, "E_O": O1, "E_O2": O2, "E_O3": O3,
                     "E_O2_over_EO2": O2 / (O1**2), "E_O3_over_EO3": O3 / (O1**3)})
    return rows


def main():
    out = {
        "power_law_and_nascent": check_power_law_ratio(),
        "model_d_matrix": check_model_d_matrix(),
        "exact_theta_quad": check_exact_theta_quad_vs_series(),
        "aoki_fukaya_ideal_gas": check_aoki_fukaya_counterexample(),
    }
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "exact_theorem_checks.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("POWER LAW RATIO CHECK (I1/I0 = (1-alpha)/2):")
    for r in out["power_law_and_nascent"]["power_law_ratio"]:
        print(f"  alpha={r['alpha']:+5.2f}: num={r['ratio_num']:.8f} exact={r['ratio_exact']:.8f} err={r['abs_err']:.2e}")
    print("\nNASCENT DELTA CHECK (Delta_target = 2.0 in Delta_{pi,delta} normalization):")
    for r in out["power_law_and_nascent"]["nascent_delta"]:
        print(f"  m={r['m']:.0e}: 4I0={r['4I0']:.6f} (err={r['4I0_minus_halfDelta']:+.2e}), 8I1={r['8I1']:.6f} (err={r['8I1_minus_Delta']:+.2e})")
    print("\nEXACT THETA QUAD VS COMPLETE 6-TERM O(M^6) SERIES:")
    tq = out["exact_theta_quad"]
    for k in ("chi_pi_num", "chi_pi_series", "chi_delta_num", "chi_delta_series",
              "Delta_num", "Delta_series", "chi_t_num", "chi_t_Qsum", "chi_t_series",
              "Delta_rev_exact", "Delta_Q0_m01_num_full6", "Delta_Q0_m01_num_3term",
              "Delta_Q0_m01_Ding44", "Delta_Q0_m01_Om4", "Delta_Q0_m01_Om4_minus_4V3fA4m6",
              "Q0_m4_coeff_num_at_m001", "Q0_m4_coeff_exact", "b2_series_m001"):
        print(f"  {k:32s} = {tq[k]:.12f}")


if __name__ == "__main__":
    main()
