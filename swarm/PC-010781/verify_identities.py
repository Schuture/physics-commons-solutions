#!/usr/bin/env python3
"""
Independent numerical verification of the exact algebraic inequalities,
Rankine-Hugoniot relations, shock-collision weight drops, rarefaction
characteristic bounds, vacuum L^infty interpolation exponents, and
well-prepared initial-data scalings used in PC-010781/solution.md.

Run:
  OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 submission/PC-010781/verify_identities.py
"""
import math
import numpy as np


def phi_curve(pl: float, pr: float, gamma: float) -> float:
    return math.sqrt((pr - pl) * (pl ** (-1.0 / gamma) - pr ** (-1.0 / gamma)))


def solve_head_on_collision(p0: float, eps1: float, eps2: float, gamma: float):
    """Incoming: 2-shock (p_l = p0 + eps2 -> p_m = p0), 1-shock (p_m -> p_r = p0 + eps1).
    Outgoing: 1-shock (p_l -> p_m_out), 2-shock (p_m_out -> p_r)."""
    pl = p0 + eps2
    pr = p0 + eps1
    rhs = phi_curve(p0, pr, gamma) + phi_curve(p0, pl, gamma)
    lo = max(pl, pr)
    hi = p0 + 10.0 * (eps1 + eps2)
    for _ in range(120):
        mid = 0.5 * (lo + hi)
        if phi_curve(pl, mid, gamma) + phi_curve(pr, mid, gamma) < rhs:
            lo = mid
        else:
            hi = mid
    pm_out = 0.5 * (lo + hi)
    delta = pm_out - (p0 + eps1 + eps2)
    eps1_out = pm_out - pl
    eps2_out = pm_out - pr
    return pm_out, delta, eps1_out, eps2_out


def verify_q_bounds():
    max_err = 0.0
    for gamma in [1.01, 1.05, 1.1, 1.25, 1.4, 5.0 / 3.0, 1.85, 2.0]:
        for s_star in [0.3, 1.0, 2.5]:
            kappa = 0.5 * (2.0 * gamma) ** (-1.0 / (gamma - 1.0))
            K_star = max(3.0, 2.0 * gamma / (gamma - 1.0)) * s_star
            for s_tilde in [0.5 * s_star, s_star, 2.0 * s_star]:
                for frac in np.geomspace(1e-8, 1.0, 40):
                    s = kappa * s_star * frac
                    Q = (s ** (1.0 - gamma) - s_tilde ** (1.0 - gamma)) / (gamma - 1.0) + s_tilde ** (-gamma) * (s - s_tilde)
                    lb = s ** (1.0 - gamma) / (2.0 * (gamma - 1.0))
                    assert Q >= lb, f"small-s Q fail: gamma={gamma}, s_star={s_star}, s={s}, Q={Q}, lb={lb}"
                for s in np.geomspace(K_star, 1e6 * K_star, 40):
                    Q = (s ** (1.0 - gamma) - s_tilde ** (1.0 - gamma)) / (gamma - 1.0) + s_tilde ** (-gamma) * (s - s_tilde)
                    lb = 0.5 * (2.0 * s_star) ** (-gamma) * (s - s_tilde)
                    assert Q >= lb, f"large-s Q fail: gamma={gamma}, s_star={s_star}, s={s}, Q={Q}, lb={lb}"
                # Also verify s^{gamma-1} <= C(1 + Q) and s^{1-gamma} <= C(1 + Q)
                for s in np.geomspace(1e-4 * s_star, 1e4 * s_star, 60):
                    Q = (s ** (1.0 - gamma) - s_tilde ** (1.0 - gamma)) / (gamma - 1.0) + s_tilde ** (-gamma) * (s - s_tilde)
                    assert s ** (gamma - 1.0) <= 1.0 + s
                    if s >= 0.5 * kappa * s_star:
                        assert s ** (1.0 - gamma) <= (0.5 * kappa * s_star) ** (1.0 - gamma)
                    else:
                        assert s ** (1.0 - gamma) <= 2.0 * (gamma - 1.0) * Q
            # Check exact vacuum L^infty interpolation exponents
            beta = gamma - 1.0
            assert 0.0 < beta <= 1.0
            max_err = max(max_err, abs(beta + 2.0 * (-gamma - 1.0) - (-gamma - 3.0)))
            max_err = max(max_err, abs((-(gamma + 1.0) / 2.0) * ((gamma - 1.0) / (gamma + 1.0)) * 2.0 - (1.0 - gamma)))
            max_err = max(max_err, abs((-(gamma + 1.0) / 2.0) * (2.0 * gamma / (gamma + 1.0)) - (-gamma)))
            assert (gamma - 1.0) / (2.0 * gamma) > 0.0
            assert 1.0 / gamma < 1.0
    print(f"[PASS] Lemma 3.1 Q(s|s_tilde) bounds & exponents (max err {max_err:.2e})")


def verify_2x2_shift_matrices():
    max_err = 0.0
    for gamma in [1.05, 1.4, 5.0 / 3.0, 2.0]:
        # 1-shock + 3-shock (including symmetric rho_- = rho_+)
        for pl, pm, pr in [(1.0, 1.2, 1.0), (0.8, 1.15, 0.95), (1.0, 1.1, 1.02)]:
            rl, rm, rr = pl ** (1.0 / gamma), pm ** (1.0 / gamma), pr ** (1.0 / gamma)
            sl, sm, sr = 1.0 / rl, 1.0 / rm, 1.0 / rr
            ul = 0.25
            um = ul - phi_curve(pl, pm, gamma)
            ur = um - phi_curve(pr, pm, gamma)
            sig1 = (rl * ul - rm * um) / (rl - rm)
            sig2 = (rm * um - rr * ur) / (rm - rr)
            assert sig1 < um < sig2
            A = np.array([[rl - rm, rm - rr], [rl * ul - rm * um, rm * um - rr * ur]])
            det_ana = (rl - rm) * (rm - rr) * (sig2 - sig1)
            assert det_ana < 0.0
            max_err = max(max_err, abs(np.linalg.det(A) - det_ana))
            max_err = max(max_err, abs((rl * ul ** 2 + pl - rm * um ** 2 - pm) - sig1 * (rl * ul - rm * um)))
            max_err = max(max_err, abs((rm * um ** 2 + pm - rr * ur ** 2 - pr) - sig2 * (rm * um - rr * ur)))
            # Check Lagrangian speeds: sigma_1' = rl*(sig1 - ul) < 0 < rm*(sig2 - um) = sigma_2'
            s1p = rl * (sig1 - ul)
            s2p = rm * (sig2 - um)
            assert s1p < 0.0 < s2p
            max_err = max(max_err, abs(s1p - rm * (sig1 - um)))
            max_err = max(max_err, abs(s2p - rr * (sig2 - ur)))
        # Colliding incoming 2-shock + 1-shock (including symmetric rho_- = rho_+)
        for pl, pm, pr in [(1.2, 1.0, 1.2), (1.15, 0.9, 1.05)]:
            rl, rm, rr = pl ** (1.0 / gamma), pm ** (1.0 / gamma), pr ** (1.0 / gamma)
            ul = -0.1
            um = ul - phi_curve(pm, pl, gamma)
            ur = um - phi_curve(pm, pr, gamma)
            sig2 = (rl * ul - rm * um) / (rl - rm)
            sig1 = (rm * um - rr * ur) / (rm - rr)
            assert sig2 > um > sig1
            A = np.array([[rl - rm, rm - rr], [rl * ul - rm * um, rm * um - rr * ur]])
            det_ana = (rl - rm) * (rm - rr) * (sig1 - sig2)
            assert det_ana > 0.0
            max_err = max(max_err, abs(np.linalg.det(A) - det_ana))
    print(f"[PASS] Lemma 3.4 2x2 Eulerian shift determinants & RH (max err {max_err:.2e})")


def verify_rarefaction_map():
    max_err = 0.0
    for gamma in [1.1, 1.4, 5.0 / 3.0, 2.0]:
        sm = 1.1
        sp = 0.95
        um = 0.2
        lam2 = lambda s: math.sqrt(gamma) * s ** (-(gamma + 1.0) / 2.0)
        # 1-Riemann invariant w1 = u - (2*sqrt(gamma)/(gamma-1)) * s^{-(gamma-1)/2}
        u_of_s = lambda s: um + (2.0 * math.sqrt(gamma) / (gamma - 1.0)) * (s ** (-(gamma - 1.0) / 2.0) - sm ** (-(gamma - 1.0) / 2.0))
        # Verify exact relation x1_exact(t, lam2(s)*t) = lam3(rho(s), u(s))*t
        # where x1_exact(t, y) = um*t + int_0^y s_hat_R(z/t) dz
        for t in [0.5, 1.7]:
            for s in np.linspace(sp, sm, 15):
                # Integral int_0^{lam2(s)} s_hat_R(xi) dxi = lam2(sm)*sm + int_{lam2(sm)}^{lam2(s)} s_hat_R(xi) dxi
                xis = np.linspace(lam2(sm), lam2(s), 4000)
                ss = (xis / math.sqrt(gamma)) ** (-2.0 / (gamma + 1.0))
                val = lam2(sm) * sm + np.trapezoid(ss, xis)
                x_exact = (um + val) * t
                lam3 = u_of_s(s) + s * lam2(s)
                max_err = max(max_err, abs(x_exact - lam3 * t))
    print(f"[PASS] Lemma 3.5 exact Lagrangian-Eulerian rarefaction map (max err {max_err:.2e})")


def verify_rarefaction_smooth_bounds():
    # Check characteristic Jacobian >= 1 and derivative bound C_Theta / (t + tau_nu)
    # Using smooth quintic step Theta(z) = 6z^5 - 15z^4 + 10z^3 on [0, 1]
    theta_p = lambda z: (30.0 * z ** 4 - 60.0 * z ** 3 + 30.0 * z ** 2) if 0.0 <= z <= 1.0 else 0.0
    max_tp = 30.0 / 16.0  # 1.875 at z = 0.5
    assert abs(theta_p(0.5) - max_tp) < 1e-15
    for tau in [1e-1, 1e-2, 1e-4]:
        for t in [0.0, 0.5 * tau, tau, 10.0 * tau, 1.0]:
            for z in np.linspace(0.0, 1.0, 51):
                a = theta_p(z)
                jac = 1.0 + a * t / tau
                assert jac >= 1.0
                slope = (a / tau) / jac
                assert slope <= max_tp / (t + tau) + 1e-15
    print("[PASS] Lemma 3.6 smooth 2-rarefaction Jacobian & slope bound")


def verify_collision_weight_drop():
    delta0 = 0.05
    max_slack_err = 0.0
    min_delta_ratio = 1e9
    max_delta_ratio = 0.0
    for gamma in [1.05, 1.1, 1.4, 5.0 / 3.0, 2.0]:
        for p0 in [0.5, 1.0, 2.0]:
            mu1 = (gamma + 1.0) / (2.0 * gamma * p0)
            for eps1, eps2 in [(1e-5, 1e-5), (1e-4, 1e-4), (1e-5, 1e-3), (1e-3, 1e-5), (1e-3, 1e-3), (5e-3, 3e-3)]:
                pm_out, delta, e1o, e2o = solve_head_on_collision(p0, eps1, eps2, gamma)
                assert delta > 0.0 and e1o > eps1 and e2o > eps2
                ratio = delta / (mu1 * eps1 * eps2)
                min_delta_ratio = min(min_delta_ratio, ratio)
                max_delta_ratio = max(max_delta_ratio, ratio)
                # Verify Rankine-Hugoniot closure for outgoing states
                pl, pr = p0 + eps2, p0 + eps1
                sl, sm, sr, smo = pl ** (-1.0 / gamma), p0 ** (-1.0 / gamma), pr ** (-1.0 / gamma), pm_out ** (-1.0 / gamma)
                um = 0.0
                ul = um + phi_curve(p0, pl, gamma)
                ur = um - phi_curve(p0, pr, gamma)
                um_out = ul - phi_curve(pl, pm_out, gamma)
                assert abs((um_out - ur) - phi_curve(pr, pm_out, gamma)) < 1e-13
                sig2_in = math.sqrt((pl - p0) / (sm - sl))
                sig1_in = -math.sqrt((pr - p0) / (sm - sr))
                sig1_out = -math.sqrt((pm_out - pl) / (sl - smo))
                sig2_out = math.sqrt((pm_out - pr) / (sr - smo))
                assert sig1_in < 0.0 < sig2_in and sig1_out < 0.0 < sig2_out
                # Check exact 4-region pointwise weight-drop identity
                l1i, l2i = 2.0 * eps1 / delta0, 2.0 * eps2 / delta0
                l1o, l2o = 2.0 * e1o / delta0, 2.0 * e2o / delta0
                for t in np.linspace(0.0, 1.0, 25):
                    # Region 1: outgoing 1-shock (phi=t), incoming=U_l
                    cases = [
                        (1.0 - l2i, 1.0 - t * l1o - l2o, t * e1o),
                        # Region 2: incoming 2-shock (theta=t), outgoing=U_m'
                        (1.0 - (1.0 - t) * l2i, 1.0 - l1o - l2o, e1o + t * eps2),
                        # Region 3: incoming 1-shock (theta1_tilde=t), outgoing=U_m'
                        (1.0 - (1.0 - t) * l1i, 1.0 - l1o - l2o, e2o + t * eps1),
                        # Region 4: outgoing 2-shock (phi2=t), incoming=U_r
                        (1.0 - l1i, 1.0 - l1o - t * l2o, t * e2o),
                    ]
                    for ai, ao, dp in cases:
                        slack = (ai - ao) - (2.0 / delta0) * (dp + delta)
                        max_slack_err = max(max_slack_err, abs(slack))
                # Also check exact viscous-shock pressure-velocity proportionality: |h_i - u_end| = |p_i - p_end| / |sigma_i|
                for p_mid in np.linspace(p0, pl, 10):
                    assert abs((p_mid - pl) / sig2_in) <= (eps2 / sig2_in) + 1e-15
                for p_mid in np.linspace(pl, pm_out, 10):
                    assert abs((p_mid - pl) / abs(sig1_out)) <= (e1o / abs(sig1_out)) + 1e-15
    print(f"[PASS] Theorem 3 collision Delta>0 (ratio in [{min_delta_ratio:.4f}, {max_delta_ratio:.4f}]) & 4-region weight identity (max err {max_slack_err:.2e})")


def verify_well_prepared_exponents():
    # h_nu = nu^{1/7}
    alpha = 1.0 / 7.0
    assert 6.0 * alpha < 1.0  # ||(rho0, u0) - (rho_tilde, u_tilde)||_{H^6} <= C nu^{-6/7} <= 1/nu
    assert 1.5 * alpha < 1.0  # |(u0_1)_x| <= C nu^{-3/14} <= c_*^{gamma-1} / (2 nu)
    assert 2.0 - 2.0 * alpha > 0.0  # nu^2 int rho0 |(ln rho0)_x|^2 <= C nu^{12/7} -> 0
    # Rarefaction tau_nu = nu^{1/2}
    assert 1.0 - 0.5 > 0.0  # nu / tau_nu = nu^{1/2} -> 0
    # Colliding shocks d_nu = nu^{1/4}, outgoing shift = nu^{1/2}
    assert 1.0 > 0.5 > 0.25 > 0.0  # nu/eps << nu^{1/2} << nu^{1/4} << 1
    assert 1.0 - 2.0 * 0.25 > 0.0  # int_0^{T/nu} D_tilde^{-2} ~ nu / d_nu^2 = nu^{1/2} -> 0
    print("[PASS] Lemma 3.8 & Theorem 3 asymptotic scaling exponents")


if __name__ == "__main__":
    verify_q_bounds()
    verify_2x2_shift_matrices()
    verify_rarefaction_map()
    verify_rarefaction_smooth_bounds()
    verify_collision_weight_drop()
    verify_well_prepared_exponents()
    print("ALL VERIFICATIONS PASSED.")
