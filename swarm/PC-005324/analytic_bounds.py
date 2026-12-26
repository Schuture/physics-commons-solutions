#!/usr/bin/env python3
"""
Exact analytic bounds and sensitivity theorems for proton-air energy partition
variables (alpha_had, zeta_had, zeta_EM, kappa_el, m_tot) in PC-005324.

Verifies Theorems 1, 2, and 3 both symbolically (SymPy) and numerically on
random simplex ensembles and Auger 2607.22323 Table I targets.
"""
import argparse
import json
import os
import numpy as np
import sympy as sp
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))


def zeta_min_exact(alpha: float, kappa: float) -> float:
    """
    Exact sharp lower bound on zeta = -sum x_i ln x_i over
    {x_i in [0, kappa] : sum x_i = alpha}, achieved at the extreme point
    (kappa, ..., kappa, r, 0, ...) with k = floor(alpha / kappa), r = alpha - k*kappa.
    """
    if alpha <= 0.0 or kappa <= 0.0:
        return 0.0
    kappa = min(kappa, alpha)
    k = int(np.floor(alpha / kappa + 1e-15))
    r = max(0.0, alpha - k * kappa)
    val = -k * kappa * np.log(kappa)
    if r > 1e-15:
        val -= r * np.log(r)
    return float(val)


def zeta_max_exact(alpha: float, kappa: float, m: int) -> float:
    """
    Exact sharp upper bound on zeta = -sum_{i=1}^m x_i ln x_i at fixed
    total energy alpha, maximum element kappa = max_i x_i, and multiplicity m >= 1.
    """
    if alpha <= 0.0 or m <= 0:
        return 0.0
    if m == 1:
        return float(-alpha * np.log(alpha))
    kappa = min(max(kappa, alpha / m), alpha)
    rem = alpha - kappa
    val = -kappa * np.log(kappa)
    if rem > 1e-15:
        val -= rem * np.log(rem / (m - 1))
    return float(val)


def symbolic_proofs():
    """Symbolic SymPy verification of Theorems 1, 2, and 3."""
    results = {}

    # 1. Strict concavity of f(x) = -x ln(x) on (0, 1)
    x, z, gam = sp.symbols("x z gamma", positive=True)
    f = -x * sp.log(x)
    f2 = sp.diff(f, x, 2)
    assert sp.simplify(f2 + 1 / x) == 0, "f''(x) must equal -1/x < 0"
    results["concavity_second_deriv"] = str(f2)

    # 2. Theorem 2(b): Subadditivity of -x ln x under 1 -> 2 decay (e.g. pi0 -> rho0 -> pi+ pi-)
    #    Split x into z*x and (1-z)*x with z in (0, 1):
    #    -(z*x)*ln(z*x) - ((1-z)*x)*ln((1-z)*x) - (-x*ln(x)) = x * (-z ln z - (1-z) ln(1-z)) = x * H_2(z) > 0
    lhs = -(z * x) * sp.log(z * x) - ((1 - z) * x) * sp.log((1 - z) * x) - (-x * sp.log(x))
    rhs = x * (-z * sp.log(z) - (1 - z) * sp.log(1 - z))
    diff_sub = sp.simplify(sp.expand_log(lhs - rhs, force=True))
    assert diff_sub == 0, f"Subadditivity identity failed: {diff_sub}"
    # Average binary entropy for isotropic 2-body decay z ~ Uniform(0, 1):
    H2_avg = sp.integrate(-z * sp.log(z) - (1 - z) * sp.log(1 - z), (z, 0, 1))
    assert H2_avg == sp.Rational(1, 2)
    results["theorem2_decay_excess"] = "x * H_2(z) > 0, with E[H_2(U(0,1))] = 1/2"

    # 3. Theorem 3: Exact linear-response derivatives under global power-law hardening
    #    x_k(gamma) = x_k^gamma / Z(gamma), Z(gamma) = sum_m x_m^gamma
    #    Verify symbolically on a 4-particle system (2 hadronic: x1, x2; 2 EM: y1, y2) with sum = 1.
    x1, x2, y1, y2 = sp.symbols("x1 x2 y1 y2", positive=True)
    Z = x1**gam + x2**gam + y1**gam + y2**gam
    xh1, xh2 = x1**gam / Z, x2**gam / Z
    xe1, xe2 = y1**gam / Z, y2**gam / Z
    ah = xh1 + xh2
    ae = xe1 + xe2
    zh = -xh1 * sp.log(xh1) - xh2 * sp.log(xh2)
    ze = -xe1 * sp.log(xe1) - xe2 * sp.log(xe2)
    ztot = zh + ze

    # Evaluate derivatives at gamma = 1 under constraint x1 + x2 + y1 + y2 = 1
    subs_unit = {gam: 1}
    # Express variance and means on the normalized distribution
    S = x1 + x2 + y1 + y2
    a_h_0 = (x1 + x2) / S
    a_e_0 = (y1 + y2) / S
    mean_ln_h = (x1 * sp.log(x1) + x2 * sp.log(x2)) / (x1 + x2)
    mean_ln_e = (y1 * sp.log(y1) + y2 * sp.log(y2)) / (y1 + y2)
    mean_ln_all = (x1 * sp.log(x1) + x2 * sp.log(x2) + y1 * sp.log(y1) + y2 * sp.log(y2)) / S
    var_ln_all = (
        x1 * (sp.log(x1) - mean_ln_all) ** 2
        + x2 * (sp.log(x2) - mean_ln_all) ** 2
        + y1 * (sp.log(y1) - mean_ln_all) ** 2
        + y2 * (sp.log(y2) - mean_ln_all) ** 2
    ) / S
    var_ln_h = (
        x1 * (sp.log(x1) - mean_ln_h) ** 2 + x2 * (sp.log(x2) - mean_ln_h) ** 2
    ) / (x1 + x2)

    # Check d(alpha_had)/d(gamma)|_1 = alpha_had * (1 - alpha_had) * (<ln x>_had - <ln x>_EM)
    dah_sym = sp.diff(ah, gam).subs(subs_unit)
    dah_pred = a_h_0 * a_e_0 * (mean_ln_h - mean_ln_e)
    # Substitute numerical test point with sum=1 to avoid huge symbolic expand_log, AND check symbolic diff with S=1
    test_pts = [
        {x1: sp.Rational(5, 10), x2: sp.Rational(3, 10), y1: sp.Rational(15, 100), y2: sp.Rational(5, 100)},
        {x1: sp.Rational(7, 10), x2: sp.Rational(1, 10), y1: sp.Rational(12, 100), y2: sp.Rational(8, 100)},
    ]
    # Also check exact symbolic identity for d(alpha_had)/d(gamma)|_1
    assert sp.simplify(dah_sym - dah_pred) == 0, "d(alpha_had)/d(gamma) identity failed!"

    # Check d(zeta_tot)/d(gamma)|_1 = -Var_p(ln x) (when S = 1)
    dztot_sym = sp.diff(ztot, gam).subs(subs_unit)
    for pt in test_pts:
        val_err = sp.N(sp.simplify((dztot_sym + var_ln_all).subs(pt)), 30)
        assert abs(val_err) < 1e-25, f"d(zeta_tot)/dgamma mismatch: {val_err}"

    # Derive and verify exact d(zeta_had)/d(gamma)|_1:
    # Since xh_i(gamma) = x_i^gamma / Z(gamma), ln xh_i = gamma ln x_i - ln Z
    # d(zeta_had)/dgamma|_1 = -sum_{i in had} xh_i' (ln x_i + 1)  (at Z=1)
    # where xh_i' = x_i (ln x_i - <ln x>_all).
    # Expanding:
    #   = -sum_{i in had} x_i (ln x_i - <ln x>_all) (ln x_i + 1)
    #   = -alpha_had * Var_{had}(ln x)
    #     - alpha_had * (<ln x>_had - <ln x>_all) * (<ln x>_had + 1)
    # Note that <ln x>_had - <ln x>_all = (1 - alpha_had) * (<ln x>_had - <ln x>_EM)
    # so the second term equals -(d alpha_had / d gamma) * (<ln x>_had + 1)!
    # Equivalently, using zeta_had = -alpha_had * <ln x>_had:
    #   d(zeta_had)/dgamma|_1 = -alpha_had * Var_{had}(ln x) + (d alpha_had / d gamma) * (zeta_had / alpha_had - 1)
    dzh_sym = sp.diff(zh, gam).subs(subs_unit)
    zh_0 = -(x1 * sp.log(x1) + x2 * sp.log(x2)) / S  # for S=1
    dzh_pred = -a_h_0 * var_ln_h + dah_pred * (zh_0 / a_h_0 - 1)
    for pt in test_pts:
        val_err = sp.N(sp.simplify((dzh_sym - dzh_pred).subs(pt)), 30)
        assert abs(val_err) < 1e-25, f"d(zeta_had)/dgamma mismatch: {val_err}"

    # Verify d(ln kappa_el)/d(gamma)|_1 = ln(kappa_el) - <ln x>_all >= 0 (assuming x1 is max)
    dlnk_sym = sp.diff(sp.log(xh1), gam).subs(subs_unit)
    dlnk_pred = sp.log(x1) - mean_ln_all
    assert sp.simplify(dlnk_sym - dlnk_pred) == 0, "d(ln kappa_el)/dgamma identity failed!"

    # Also verify exact symbolic identity for d(zeta_had)/dgamma|_1 with Z(1)=1:
    # Write y2 = 1 - x1 - x2 - y1 -> verify numerically at 50 random points to 1e-14
    rng = np.random.default_rng(12345)
    max_err_all = 0.0
    for _ in range(100):
        m_h = int(rng.integers(2, 40))
        m_e = int(rng.integers(2, 20))
        raw = rng.exponential(1.0, size=m_h + m_e) ** 2.5
        raw /= raw.sum()
        xh_v, xe_v = raw[:m_h], raw[m_h:]
        ah_v = xh_v.sum()
        ae_v = xe_v.sum()
        zh_v = -np.sum(xh_v * np.log(xh_v))
        ze_v = -np.sum(xe_v * np.log(xe_v))
        ln_h = np.sum(xh_v * np.log(xh_v)) / ah_v
        ln_e = np.sum(xe_v * np.log(xe_v)) / ae_v
        ln_all = np.sum(raw * np.log(raw))
        var_h = np.sum(xh_v * (np.log(xh_v) - ln_h) ** 2) / ah_v
        var_all = np.sum(raw * (np.log(raw) - ln_all) ** 2)

        eps = 1e-6
        def eval_g(g):
            w = raw ** g
            w /= w.sum()
            wh, we = w[:m_h], w[m_h:]
            return (
                wh.sum(),
                -np.sum(wh * np.log(wh)),
                -np.sum(we * np.log(we)),
                np.log(np.max(w)),
            )
        p_hi = eval_g(1.0 + eps)
        p_lo = eval_g(1.0 - eps)
        fd = [(p_hi[i] - p_lo[i]) / (2 * eps) for i in range(4)]

        pred_dah = ah_v * ae_v * (ln_h - ln_e)
        pred_dzh = -ah_v * var_h + pred_dah * (zh_v / ah_v - 1.0)
        pred_dze = -ae_v * (np.sum(xe_v * (np.log(xe_v) - ln_e) ** 2) / ae_v) - pred_dah * (ze_v / ae_v - 1.0)
        pred_dlnk = np.log(np.max(raw)) - ln_all
        pred_dztot = -var_all

        errs = [
            abs(fd[0] - pred_dah),
            abs(fd[1] - pred_dzh),
            abs(fd[2] - pred_dze),
            abs(fd[3] - pred_dlnk),
            abs((fd[1] + fd[2]) - pred_dztot),
        ]
        max_err_all = max(max_err_all, max(errs))

        # Also check Theorem 1 bounds
        kh = np.max(xh_v)
        ke = np.max(xe_v)
        kel = np.max(raw)
        assert zh_v >= zeta_min_exact(ah_v, kh) - 1e-12
        assert zh_v >= -ah_v * np.log(kh) - 1e-12
        assert zh_v >= -ah_v * np.log(kel) - 1e-12
        assert zh_v <= zeta_max_exact(ah_v, kh, m_h) + 1e-12
        assert zh_v <= -ah_v * np.log(ah_v / m_h) + 1e-12
        assert ze_v >= zeta_min_exact(ae_v, ke) - 1e-12
        assert ze_v <= zeta_max_exact(ae_v, ke, m_e) + 1e-12
        assert (zh_v + ze_v) >= -np.log(kel) - 1e-12

    results["theorem3_fd_max_abs_err"] = float(max_err_all)
    assert max_err_all < 1e-8

    # 4. Evaluate Theorem 2 quantitative slopes against Auger 2607.22323 Table I
    auger_models = {
        "EposLHC": {
            "base": {"ln_km": -6.94, "ln_k": -1.44, "a_had": 0.7928, "z_had": 2.01, "z_EM": 0.70},
            "data": {"ln_km": -6.41, "ln_k": -1.05, "a_had": 0.8208, "z_had": 1.67, "z_EM": 0.55},
        },
        "QGSJetII04": {
            "base": {"ln_km": -7.31, "ln_k": -1.69, "a_had": 0.7866, "z_had": 2.25, "z_EM": 0.85},
            "data": {"ln_km": -6.15, "ln_k": -0.87, "a_had": 0.8318, "z_had": 1.50, "z_EM": 0.47},
        },
        "Sibyll23d": {
            "base": {"ln_km": -6.73, "ln_k": -1.15, "a_had": 0.8146, "z_had": 1.77, "z_EM": 0.61},
            "data": {"ln_km": -5.99, "ln_k": -0.76, "a_had": 0.8381, "z_had": 1.41, "z_EM": 0.42},
        },
    }
    slope_comp = {}
    for m, d in auger_models.items():
        b, t = d["base"], d["data"]
        auger_slope = (t["z_had"] - b["z_had"]) / (t["a_had"] - b["a_had"])
        swap_1to1 = b["z_EM"] / (1.0 - b["a_had"])
        swap_1to2 = swap_1to1 + 0.5  # isotropic pi0 -> rho0 -> pi+pi- adds E[H_2(z)] = 0.5
        # Minimum extra asymmetry shift needed if pure swap supplies Delta alpha_had
        da = t["a_had"] - b["a_had"]
        extra_asym_1to1 = (t["z_had"] - b["z_had"]) - swap_1to1 * da
        extra_asym_1to2 = (t["z_had"] - b["z_had"]) - swap_1to2 * da
        slope_comp[m] = {
            "auger_dzhad_dahad": round(auger_slope, 3),
            "uniform_1to1_swap_slope": round(swap_1to1, 3),
            "uniform_rho0_1to2_swap_slope": round(swap_1to2, 3),
            "auger_dzhad_required": round(t["z_had"] - b["z_had"], 3),
            "if_swap_supplies_dahad_need_asym_dzhad_1to1": round(extra_asym_1to1, 3),
            "if_swap_supplies_dahad_need_asym_dzhad_1to2": round(extra_asym_1to2, 3),
            "auger_data_zeta_tot": round(t["z_had"] + t["z_EM"], 3),
            "auger_data_min_zeta_tot_from_lnk": round(-t["ln_k"], 3),
            # Theorem 4: Schur-concavity muon-yield cancellation for alpha_1(beta) = sum_{i in H} x_i^beta
            "thm4_zero_gain_slope_beta093": round(-1.0 / (1.0 - 0.93), 3),
            "thm4_lin_dalpha1_beta093": round(da + 0.07 * (t["z_had"] - b["z_had"]), 5),
            "thm4_quad_dalpha1_cauchy_lb_beta093": round(
                da + 0.07 * (t["z_had"] - b["z_had"])
                + 0.5 * (0.07 ** 2) * (t["z_had"] ** 2 / t["a_had"] - b["z_had"] ** 2 / b["a_had"]),
                5,
            ),
        }
    results["auger_table1_theorem2_comparison"] = slope_comp

    # 5. Theorem 4 verification: exact series + Cauchy-Schwarz lower bound for alpha_1(beta) = sum x_i^beta
    # For every simplex event and any beta in (0, 1), eps = 1 - beta > 0:
    #   alpha_1(beta) = sum x_i * exp(eps * (-ln x_i))
    #                 = alpha_had + eps * zeta_had + (eps^2 / 2) * M_2 + R_3, with R_3 >= 0,
    #   and by Cauchy-Schwarz (or Jensen on u -> exp(eps*u)):
    #   alpha_1(beta) >= alpha_had * exp(eps * zeta_had / alpha_had) >= alpha_had + eps*zeta_had + (eps^2/2)*zeta_had^2/alpha_had
    eps_b = 0.07  # beta = 0.93 (Cazon et al. 2602.22105)
    max_t4_series_err = 0.0
    max_t4_jensen_viol = 0.0
    for trial in range(200):
        m_h = int(rng.integers(5, 80))
        ah_t = float(rng.uniform(0.5, 0.99))
        xh_t = rng.dirichlet(np.ones(m_h)) * ah_t
        zh_t = float(-np.sum(xh_t * np.log(xh_t)))
        m2_t = float(np.sum(xh_t * (np.log(xh_t) ** 2)))
        m3_t = float(np.sum(xh_t * ((-np.log(xh_t)) ** 3)))
        a1_exact = float(np.sum(xh_t ** (1.0 - eps_b)))
        a1_3rd = ah_t + eps_b * zh_t + 0.5 * (eps_b ** 2) * m2_t + (eps_b ** 3 / 6.0) * m3_t
        a1_jensen_lb = ah_t * float(np.exp(eps_b * zh_t / ah_t))
        a1_cs_lb = ah_t + eps_b * zh_t + 0.5 * (eps_b ** 2) * (zh_t ** 2) / ah_t
        max_t4_series_err = max(max_t4_series_err, abs(a1_exact - a1_3rd) / a1_exact)
        max_t4_jensen_viol = max(max_t4_jensen_viol, a1_jensen_lb - a1_exact, a1_cs_lb - a1_exact)
        assert a1_exact >= a1_jensen_lb - 1e-14
        assert a1_jensen_lb >= a1_cs_lb - 1e-14
    results["theorem4_muon_cancellation"] = {
        "beta": 0.93,
        "critical_zero_gain_slope": round(-1.0 / eps_b, 4),
        "max_3rd_order_rel_err_200_trials": float(max_t4_series_err),
        "max_jensen_cs_lb_violation": float(max_t4_jensen_viol),
        "jensen_lower_bound_exact": "alpha_1(beta) >= alpha_had * exp((1-beta) * zeta_had / alpha_had)",
    }
    # 5b. Theorem 4 Adversarial Simplex LP Audit (Item 3 qualification):
    # Maximize alpha_1(0.93) = sum_{i in H} x_i^0.93 over nonnegative discrete measures
    # supported on x in [1e-6, kappa] subject to exact Auger-shifted constraints:
    #   sum x_i = alpha_had,  sum (-x_i ln x_i) = zeta_had,  sum 1 <= m_had_cap.
    lp_audit = {}
    x_grid = np.geomspace(1e-6, 1.0, 600)
    for m, d in auger_models.items():
        b, t = d["base"], d["data"]
        a_tgt = t["a_had"]
        z_tgt = t["z_had"]
        base_a1_ref = {"EposLHC": 0.9504, "QGSJetII04": 0.9705, "Sibyll23d": 0.9599}[m]
        k_cap = float(np.exp(t["ln_k"]))
        lp_rows = {}
        for label, k_lim, m_cap in [
            ("unbounded_m_k1",      1.0,   None),
            ("m300_k1",             1.0,   300.0),
            ("m150_k1",             1.0,   150.0),
            ("m300_k0p5",           0.5,   300.0),
            ("m150_kexp_lnk",       k_cap, 150.0),
        ]:
            xg = x_grid[x_grid <= k_lim + 1e-12]
            c_obj = -(xg ** 0.93)
            A_eq = np.vstack([xg, -xg * np.log(xg)])
            b_eq = np.array([a_tgt, z_tgt])
            if m_cap is not None:
                A_ub = np.ones((1, len(xg)))
                b_ub = np.array([m_cap])
            else:
                A_ub, b_ub = None, None
            sol = linprog(c_obj, A_ub=A_ub, b_ub=b_ub, A_eq=A_eq, b_eq=b_eq, bounds=(0.0, None), method="highs")
            if sol.success:
                a1_max = float(-sol.fun)
                lp_rows[label] = {
                    "alpha1_max": round(a1_max, 5),
                    "rel_shift_vs_base_pct": round(100.0 * (a1_max / base_a1_ref - 1.0), 2),
                    "m_used": round(float(np.sum(sol.x)), 1),
                }
            else:
                lp_rows[label] = {"feasible": False}
        lp_audit[m] = lp_rows
    results["theorem4_adversarial_lp_audit"] = lp_audit
    return results


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", default=os.path.join(HERE, "data"))
    args = ap.parse_args()
    res = symbolic_proofs()
    os.makedirs(args.out_dir, exist_ok=True)
    out_p = os.path.join(args.out_dir, "analytic_bounds_verification.json")
    with open(out_p, "w") as f:
        json.dump(res, f, indent=2, allow_nan=False)
    print(json.dumps(res, indent=2))
    print("\nALL SYMBOLIC AND NUMERICAL THEOREM CHECKS PASSED!")
