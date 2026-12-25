#!/usr/bin/env python3
"""
Stage 1: Exact asymptotic analysis and high-precision numerical verification of the
two approximate SJA flow equations in arXiv:2605.05445v2:
  1. Heuristic flow (Eq. eq:Heuristic): d(theta)/dw = f(theta) * w^(theta - 1)
     Equivalently, with Gamma = -log(w): d(theta)/dGamma = -f(theta) * exp(-theta * Gamma).
     Checks the exact asymptotic of Gamma_c = -log(w_c) as theta_0 -> theta_c^-.
     Compares against:
       (a) Eq. line 961 of 2605.05445v2: log(Gamma_c) ~ sqrt(-log(Delta))
       (b) Standard BKT (Kosterlitz 1973): log(Gamma_c) ~ C / sqrt(Delta)
       (c) Power law in w_c: log(Gamma_c) ~ log(-log(Delta))
  2. Perturbed functional flow (Eq. eqn:qlFlowPerturbed) in (ell, Gamma) variables:
       d_Gamma q - d_ell q + (exp(-ell/eps)/eps) q = 2 Q(eps) (P_s * q)
     Compares the exact PDE solution (no bounded-theta assumption) against the
     approximate analytical solution Eq. (eq:solution_functional) / (eqn:FunctionalCriticalwc).
"""
import json
import math
import numpy as np
from scipy.integrate import solve_ivp
import mpmath as mp

mp.mp.dps = 50


def integrate_heuristic(theta0, f_func, Gamma0=0.0, Gamma_max=1e12, theta_stop=-5.0,
                        rtol=1e-12, atol=1e-14):
    """Integrate d(theta)/dGamma = -f(theta)*exp(-theta*Gamma) until theta == theta_stop
    or Gamma == Gamma_max. Returns (diverged, Gamma_c, theta_end).

    Change variable to s = log(Gamma) when Gamma >= 1 to handle huge Gamma_c cleanly:
      d(theta)/ds = -Gamma * f(theta) * exp(-theta * Gamma).
    Even better: use u = theta * Gamma (and s = log Gamma) so exp(-u) never overflows/underflows!
      du/ds = u - Gamma^2 * f(u/Gamma) * exp(-u)
            = u - f(u/Gamma) * exp(2s - u).
    Wait: for Gamma0 = 0 (w0 = 1), integrate in Gamma up to Gamma = 1 first.
    """
    if Gamma0 < 1.0:
        def rhs_G(G, y):
            th = y[0]
            arg = -th * G
            if arg > 500:
                return [-1e300]
            return [-f_func(th) * math.exp(arg)]

        def ev_stop(G, y):
            return y[0] - theta_stop
        ev_stop.terminal = True
        ev_stop.direction = -1

        sol = solve_ivp(rhs_G, (Gamma0, 1.0), [theta0], method='Radau',
                        events=ev_stop, rtol=rtol, atol=atol, max_step=0.05)
        if len(sol.t_events[0]) > 0:
            return True, float(sol.t_events[0][0]), float(theta_stop)
        th1 = float(sol.y[0, -1])
        G1 = 1.0
    else:
        th1 = theta0
        G1 = Gamma0

    # Integrate in (s, u) where s = log(G), u = theta * G
    s0 = math.log(G1)
    s_max = math.log(Gamma_max)
    u0 = th1 * G1

    def rhs_s(s, y):
        u = y[0]
        G = math.exp(s)
        th = u / G
        expo = 2.0 * s - u
        if expo > 700.0:
            return [-math.exp(700.0)]
        return [u - f_func(th) * math.exp(expo)]

    def ev_div(s, y):
        # Stop when u drops below -20 (deep in runaway regime; theta_stop = -5 or u = -20)
        G = math.exp(s)
        th = y[0] / G
        return max(th - theta_stop, y[0] + 25.0)
    ev_div.terminal = True
    ev_div.direction = -1

    # Also detect escape to localized phase: once u - 2*s > 60 and s > 2,
    # exp(2s - u) < exp(-60), so du/ds ≈ u and theta saturates!
    def ev_loc(s, y):
        return (y[0] - 2.0 * s) - 60.0 if s > 2.0 else -1.0
    ev_loc.terminal = True
    ev_loc.direction = 1

    # Use dense stepping for high accuracy around separatrix
    sol = solve_ivp(rhs_s, (s0, s_max), [u0], method='Radau',
                    events=[ev_div, ev_loc], rtol=rtol, atol=atol)
    if len(sol.t_events[0]) > 0:
        s_hit = float(sol.t_events[0][0])
        # Refine from u = -25 to theta = theta_stop? The extra delta_s is O(exp(-2s))!
        # Let's refine in Gamma from s_hit - small to exact theta_stop only if Gamma is modest
        G_hit = math.exp(s_hit)
        return True, G_hit, float(sol.y_events[0][0][0] / G_hit)
    if len(sol.t_events[1]) > 0:
        G_end = math.exp(float(sol.t_events[1][0]))
        return False, G_end, float(sol.y_events[1][0][0] / G_end)
    G_end = math.exp(float(sol.t[-1]))
    return False, G_end, float(sol.y[0, -1] / G_end)


def integrate_heuristic_mp(theta0_str, f0_val, slope=0.0, Gamma0=0.0, s_max=20.0):
    """High-precision check using u = theta * Gamma, s = log(Gamma) in RK4 with mpmath."""
    mp.mp.dps = 55
    f0 = mp.mpf(str(f0_val))
    sl = mp.mpf(str(slope))
    th = mp.mpf(theta0_str)

    def f_mp(t):
        return f0 * (1 - sl * t)

    if Gamma0 < 1.0:
        nstep = 40
        h = (mp.mpf(1) - mp.mpf(Gamma0)) / nstep
        G = mp.mpf(Gamma0)
        for _ in range(nstep):
            k1 = -f_mp(th) * mp.exp(-th * G)
            k2 = -f_mp(th + h * k1 / 2) * mp.exp(-(th + h * k1 / 2) * (G + h / 2))
            k3 = -f_mp(th + h * k2 / 2) * mp.exp(-(th + h * k2 / 2) * (G + h / 2))
            k4 = -f_mp(th + h * k3) * mp.exp(-(th + h * k3) * (G + h))
            th += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
            G += h
            if th < -5:
                return True, float(G), float(mp.log(G))
        u = th
        s = mp.mpf(0)
    else:
        s = mp.log(mp.mpf(Gamma0))
        u = th * mp.mpf(Gamma0)

    def rhs(sv, uv):
        ex = 2 * sv - uv
        if ex > 80:
            return None
        G = mp.exp(sv)
        return uv - f_mp(uv / G) * mp.exp(ex)

    # Analytical asymptotic escape test: once u > 2s + 25 and s > 2,
    # exp(2s - u) < 1.4e-11, and u grows like e^s, so exp(2s - u) decays super-exponentially!
    # Check: d(u - 2s)/ds = u - 2 - f*exp(2s-u) > 25!
    ds = mp.mpf('0.05')
    n_iter = 0
    while s < s_max and n_iter < 20000:
        n_iter += 1
        if u < -30:
            return True, float(mp.exp(s)) if s < 700 else float('inf'), float(s)
        if u - 2 * s > 35 and u > 3:
            # Proven localized: f_mp(u/G)*exp(2s-u) < f0*exp(-35) << 1, and d(u-2s)/ds > 1 forever!
            return False, float('inf'), float(s)
        r1 = rhs(s, u)
        if r1 is None:
            return True, float(mp.exp(s)) if s < 700 else float('inf'), float(s)
        # Note: in the localized regime where u is large and exponential term is tiny,
        # the exact solution is u(s) ~ u0 * exp(s), so we can step smoothly in theta = u/G!
        ds_use = min(ds, mp.mpf('0.3') / max(abs(r1), mp.mpf('0.1')))
        ds_use = max(ds_use, mp.mpf('1e-6'))
        r2 = rhs(s + ds_use / 2, u + ds_use * r1 / 2)
        if r2 is None:
            ds /= 2; continue
        r3 = rhs(s + ds_use / 2, u + ds_use * r2 / 2)
        if r3 is None:
            ds /= 2; continue
        r4 = rhs(s + ds_use, u + ds_use * r3)
        if r4 is None:
            ds /= 2; continue
        u_new = u + ds_use * (r1 + 2 * r2 + 2 * r3 + r4) / 6
        if abs(u_new - u) > 0.8 and ds_use > 1e-5:
            ds = ds_use / 2; continue
        s_prev, u_prev = s, u
        s += ds_use
        u = u_new
        if u < -30:
            frac = (-30 - u_prev) / (u - u_prev)
            s_cross = s_prev + frac * ds_use
            return True, float(mp.exp(s_cross)) if s_cross < 700 else float('inf'), float(s_cross)
        if abs(u - u_prev) < 0.2 and ds < 0.1:
            ds = min(ds * 1.5, 0.1)
    return False, float('inf'), float(s)


def find_theta_c_mp(f0_val, slope=0.0, Gamma0=0.0, s_max=20.0, iters=150):
    mp.mp.dps = 55
    lo = mp.mpf('0.0')
    hi = mp.mpf('0.99')
    # First bracket with float64 Radau? Fast mpmath bisection with s_max=20 takes ~1 sec!
    for _ in range(iters):
        mid = (lo + hi) / 2
        div, _, _ = integrate_heuristic_mp(mp.nstr(mid, 50), f0_val, slope, Gamma0, s_max)
        if div:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def solve_heuristic_study():
    results = {}
    cases = [
        ("const_f0.1", 0.1, 0.0),
        ("linear_f0.1_slope1", 0.1, 1.0),  # exact plot_BoE_flow.py: f(theta) = 0.1*(1-theta)
        ("const_f1.0", 1.0, 0.0),
    ]
    for name, f0, slope in cases:
        print(f"\n=== Heuristic flow case: {name} (f0={f0}, slope={slope}) ===", flush=True)
        tc = find_theta_c_mp(f0, slope, Gamma0=0.0, s_max=20.0, iters=150)
        print(f"  theta_c = {mp.nstr(tc, 25)}", flush=True)
        # Check logarithmic exponents of Delta = theta_c - theta_0 across 40 decades!
        log10_deltas = [1, 2, 3, 4, 6, 8, 10, 14, 18, 22, 26, 30, 35, 40]
        rows = []
        for ld in log10_deltas:
            delta = mp.power(10, -ld)
            th0 = tc - delta
            div, Gc, sc = integrate_heuristic_mp(mp.nstr(th0, 50), f0, slope, Gamma0=0.0, s_max=20.0)
            assert div, f"Expected divergence at 10^-{ld}"
            L = float(mp.log(1 / delta))  # -log(Delta)
            sqrtL = math.sqrt(L)
            # Asymptotic formula derived analytically:
            # Let's compare sc = log(Gamma_c) against sqrtL, and compute
            # sc - sqrtL, and check sc - (sqrtL + 0.5*log(sqrtL) + const)
            # Wait: check sign of subleading term from L_c^2 - L_c*log(L_c) + (log(f0)-log(2))*L_c = L + C
            # => L_c = sqrt(L) + 0.5*log(sqrt(L)) + 0.5*(log(2)-log(f0)) + o(1)
            pred_2 = sqrtL + 0.5 * math.log(sqrtL) + 0.5 * (math.log(2.0) - math.log(f0))
            diff_asym = sc - pred_2
            ratio_sqrt = sc / sqrtL
            # Also check exact BKT predictor: sc * sqrt(delta)
            bkt_ratio = sc * float(mp.sqrt(delta))
            rows.append({
                "log10_delta": ld,
                "neg_log_delta": L,
                "log_Gamma_c": sc,
                "ratio_to_sqrt_neg_log_delta": ratio_sqrt,
                "diff_minus_leading_and_subleading": diff_asym,
                "sc_times_sqrt_delta_BKT": bkt_ratio,
            })
            print(f"  Delta=1e-{ld:2d}: log(Gc)={sc:10.5f}, sqrt(-logD)={sqrtL:8.5f}, "
                  f"ratio={ratio_sqrt:.6f}, sc-pred2={diff_asym:+.5f}, sc*sqrt(D)={bkt_ratio:.3e}")

        # Verify against exact reference prediction:
        # Compare fits on log10_delta in [6, 40]:
        xs = np.array([r["neg_log_delta"] for r in rows if r["log10_delta"] >= 6])
        ys = np.array([r["log_Gamma_c"] for r in rows if r["log10_delta"] >= 6])
        ds = np.exp(-xs)

        # Model 1: True heuristic asymptotic: y = a * sqrt(x) + b * log(x) + c
        X1 = np.column_stack([np.sqrt(xs), np.log(xs), np.ones_like(xs)])
        b1, *_ = np.linalg.lstsq(X1, ys, rcond=None)
        rmse1 = float(np.sqrt(np.mean((ys - X1 @ b1) ** 2)))

        # Model 2: Pure sqrt(-log Delta): y = a * sqrt(x) + c
        X2 = np.column_stack([np.sqrt(xs), np.ones_like(xs)])
        b2, *_ = np.linalg.lstsq(X2, ys, rcond=None)
        rmse2 = float(np.sqrt(np.mean((ys - X2 @ b2) ** 2)))

        # Model 3: Standard BKT: y = a * exp(x/2) + c  (i.e. a / sqrt(Delta) + c)
        # Fit on [6, 22] to avoid huge leverage distortion, actually check log(y) vs x/2
        log_ys = np.log(ys)
        X3 = np.column_stack([xs, np.ones_like(xs)])  # power law in Gamma_c: log(Gc) = p*(-log D) + c
        b3, *_ = np.linalg.lstsq(X3, log_ys, rcond=None)
        rmse3_logy = float(np.sqrt(np.mean((log_ys - X3 @ b3) ** 2)))
        # And power law in w_c: log(wc) = -Gc ~ -Delta^(-p) => log(Gc) = p*(-log D) + c
        # Wait: standard BKT is log(Gc) = -0.5 * log(Delta) + c = 0.5 * x + c (same form with p=0.5)!
        # Power law in w_c is Gc = -log(wc) ~ -p*log(Delta) + c = p*x + c!
        X4 = np.column_stack([xs, np.ones_like(xs)])
        b4, *_ = np.linalg.lstsq(X4, ys, rcond=None)
        rmse4 = float(np.sqrt(np.mean((ys - X4 @ b4) ** 2)))

        # Model 5: Power law in sqrt(x): log(y) = p * log(x) + c (expect p = 0.5!)
        X5 = np.column_stack([np.log(xs), np.ones_like(xs)])
        b5, *_ = np.linalg.lstsq(X5, log_ys, rcond=None)
        rmse5_logy = float(np.sqrt(np.mean((log_ys - X5 @ b5) ** 2)))

        print(f"  Fit summary (Delta in [1e-40, 1e-6]):")
        print(f"    y = a*sqrt(x) + b*log(x) + c: a={b1[0]:.6f}, b={b1[1]:.6f} (theory 1.0, 0.25), c={b1[2]:.5f}, RMSE={rmse1:.3e}")
        print(f"    y = a*sqrt(x) + c:            a={b2[0]:.6f}, c={b2[1]:.5f}, RMSE={rmse2:.3e}")
        print(f"    y = a*x + c (power-law wc):   a={b4[0]:.6f}, c={b4[1]:.5f}, RMSE={rmse4:.3e}")
        print(f"    log(y) = p*x + c (BKT p=0.5): p={b3[0]:.6f}, RMSE_logy={rmse3_logy:.3e}")
        print(f"    log(y) = p*log(x) + c:        p={b5[0]:.6f} (theory 0.5), RMSE_logy={rmse5_logy:.3e}")

        results[name] = {
            "f0": f0,
            "slope": slope,
            "theta_c": mp.nstr(tc, 25),
            "rows": rows,
            "fits_1e-6_to_1e-40": {
                "asym_a_b_c": [float(v) for v in b1],
                "asym_rmse": rmse1,
                "pure_sqrt_a_c": [float(v) for v in b2],
                "pure_sqrt_rmse": rmse2,
                "power_law_wc_a_c": [float(v) for v in b4],
                "power_law_wc_rmse": rmse4,
                "bkt_log_y_p_c": [float(v) for v in b3],
                "bkt_rmse_logy": rmse3_logy,
                "log_log_Gc_vs_neg_log_D_p_c": [float(v) for v in b5],
                "log_log_rmse_logy": rmse5_logy,
            },
        }
    return results


def solve_perturbed_functional_pde(theta0, c=0.013, eps=0.1, A_pref=0.5,
                                   ell_min=-2.0, ell_max=40.0, N_ell=2100,
                                   Gamma_max=30.0, dGamma=0.005):
    """Numerically solve Eq. (eqn:qlFlowPerturbed) in 2605.05445v2:
       d_Gamma q - d_ell q + n_dec(ell|Gamma) = 2 Q(eps|Gamma) (P_s * q)(ell|Gamma)
    with n_dec(ell|Gamma) = (exp(-ell/eps)/eps) * q(ell|Gamma),
         Q(eps|Gamma) = int n_dec(ell|Gamma) d_ell,
    and P_s(ell_s | Gamma) from sin(eta/2) with tan(eta) = 2w/omega,
    omega ~ triangular on [-1,1] (p_omega(0)=1, or uniform so p_s ~ A*exp(-Gamma) at s=1/sqrt(2)).
    Here use the exact angle distribution from p_omega(omega) = (1-|omega|) on [-1,1],
    which gives P_s(ell_s | Gamma) explicitly for ell_s >= log(sqrt(2))!
    For small w = exp(-Gamma), P_s(s|Gamma) ds = 2 p_omega(omega) |domega/ds| ds.
    Since omega = 2w / tan(eta) = 2w (1 - 2s^2) / (2s sqrt(1-s^2)) = w(1-2s^2)/(s sqrt(1-s^2)):
      |domega/ds| = w / (s^2 (1-s^2)^(3/2)).
    In terms of ell_s = -log(s), ds = s d(ell_s), so for ell_s >= 0.5*log(2):
      P_s(ell_s | Gamma) = 2 * p_omega(omega) * w / (s * (1-s^2)^(3/2)),
    with s = exp(-ell_s) and omega = w*(1-2s^2)/(s*sqrt(1-s^2)) in [0, 1].
    And check A_eps from Appendix A:
      A_eps * exp(-Gamma) / 2 = int_{1/sqrt(2)}^? s^{1/eps} P_s(s|Gamma) ds
      (for small eps, dominated by s -> 1/sqrt(2), where P_s(1/sqrt(2)) = 2 * 1 * w / (0.5 * 0.5^(3/2)) = 8*sqrt(2)*w!).
    """
    dl = (ell_max - ell_min) / N_ell
    ell = ell_min + (np.arange(N_ell) + 0.5) * dl
    # Initial condition: q(ell|0) = c * exp((1 - theta0)*ell) for ell >= 0, 0 for ell < 0
    q = np.where(ell >= 0.0, c * np.exp((1.0 - theta0) * ell), 0.0)
    # Wait: advecting q rightward->leftward uses upwind scheme: -d_ell q means characteristics move to smaller ell!
    # At right boundary ell_max, supply analytic boundary condition c * exp((1-theta0)*(ell_max + Gamma)).
    dec_weight = np.exp(-ell / eps) / eps
    # Cap dec_weight at ell < 0 to prevent huge stiffness: wait, in exact Eq. (eqn:ndecAssumption),
    # exp(-ell/eps)/eps blows up for ell < 0! That's why we restrict q to ell >= 0 (or small buffer)
    # and enforce exact integral Q(eps) from ell >= 0, matching Appendix A's one-sided Laplace transform!
    # Wait: verify Appendix A lines 1055-1065: Q(T|0) = (1/T) int_0^inf exp(-gamma/T) q(gamma|0) dgamma!
    # YES! Appendix A explicitly integrates from 0 to inf!
    mask_pos = ell >= 0.0
    ell_p = ell[mask_pos]
    N_p = len(ell_p)
    q = c * np.exp((1.0 - theta0) * ell_p)
    dec_w = np.exp(-ell_p / eps) / eps
    # Compute exact A_eps for this (eps, p_omega(0)=1) using Appendix A:
    s_grid = np.linspace(1e-6, 1.0 / math.sqrt(2.0), 4000)
    ds = s_grid[1] - s_grid[0]
    # Note: for small w, 2*p_omega(0)*w/(s^2*(1-s^2)^(3/2))
    # Integral of s^(1/eps) * 2 / (s^2*(1-s^2)^(3/2)) ds
    s_cut = 1.0 / math.sqrt(2.0)
    P_s_coeff = 2.0 / (s_grid**2 * (1.0 - s_grid**2) ** 1.5)
    # Normalize check: integral over omega in [0, 1] gives 1 => for finite w, truncate omega <= 1!
    # At w = 1, omega_max = 1 gives s_min = sin(0.5*arctan(2)). For w << 1, P_s(s|Gamma) ~ w * P_s_coeff.
    # For small eps, the exact asymptotic coefficient A_eps = 2 * int s^(1/eps) P_s_coeff ds:
    A_eps_exact = 2.0 * float(np.trapezoid((s_grid ** (1.0 / eps)) * P_s_coeff, s_grid))
    # Note: factor 2 in front of Q*P_s in Eq. (eqn:qlFlowPerturbed) gives f(eps|Gamma) = 2 * E[|s|^(1/eps)] = A_eps_exact * exp(-Gamma)!

    # Precompute convolution kernel K_s(j) for P_s(ell_s | Gamma=inf) / w in bins of width dl
    # Note: P_s is supported on ell_s >= 0.5*log(2) ≈ 0.34657!
    # Since (P_s * q)(ell) = int_{0.34657}^{ell} P_s(ell_s) q(ell - ell_s) d(ell_s),
    # because q(ell < 0) = 0, this is a strictly causal convolution!
    ell_s_min = 0.5 * math.log(2.0)
    # For small w, omega <= 1 => s >= w / (1 + sqrt(1 + ...)) ~ w, so ell_s <= Gamma + O(1)
    # Use fftconvolve on the causal grid!
    Gammas = []
    Qs = []
    q0s = []
    thetas_prev = None
    G = 0.0
    n_steps = int(Gamma_max / dGamma)
    # Explicit RK2 (or semi-implicit in dec_w) with Courant <= 0.5: require dGamma <= 0.5*dl
    dG_sub = min(dGamma, 0.4 * dl)
    sub_per_out = max(1, int(round(dGamma / dG_sub)))
    dG = dGamma / sub_per_out

    for step in range(n_steps):
        if step % 1 == 0:
            # Record Q(eps|Gamma) = int dec_w * q d_ell
            Q_val = float(np.sum(dec_w * q) * dl)
            Gammas.append(G)
            Qs.append(Q_val)
            q0s.append(float(q[0]))
            if Q_val > 1e6 or not np.isfinite(Q_val):
                break
        for _ in range(sub_per_out):
            w = math.exp(-G)
            # Build P_s kernel on [0, ell_p[-1]-ell_p[0]] with exact finite-w cutoff
            # Exact mass in each bin j: int_{j*dl}^{(j+1)*dl} P_s(u) du = F_omega(omega(j*dl)) - F_omega(omega((j+1)*dl))
            # where F_omega(omega) = P(|Omega| <= omega) = 2*omega - omega^2 for omega in [0,1], 1 for omega > 1.
            edges = np.arange(N_p + 1) * dl
            s_e = np.exp(-edges)
            # Avoid s_e >= 1/sqrt(2): cap omega at inf for edges < ell_s_min
            om_e = np.where(edges > ell_s_min,
                            w * (1.0 - 2.0 * s_e**2) / np.maximum(s_e * np.sqrt(np.maximum(1.0 - s_e**2, 1e-30)), 1e-30),
                            0.0)
            om_clip = np.clip(om_e, 0.0, 1.0)
            cdf_e = 2.0 * om_clip - om_clip**2
            # As ell_s increases, s decreases and |omega| INCREASES from 0 (at ell_s_min) to inf (at ell_s -> inf)!
            ps_mass = np.maximum(cdf_e[1:] - cdf_e[:-1], 0.0)
            # Note: since edges = [0, dl, 2dl, ...], ps_mass[j] integrates P_s on [j*dl, (j+1)*dl]
            # Shift by 0.5*dl midpoint is automatic in discrete convolution if we do standard np.convolve/FFT
            # Compute convolution via FFT
            L_fft = 1 << (2 * N_p - 1).bit_length()
            conv = np.fft.irfft(np.fft.rfft(q, L_fft) * np.fft.rfft(ps_mass, L_fft), L_fft)[:N_p]

            Q_val = float(np.sum(dec_w * q) * dl)
            # Exact right boundary value (growing with Gamma since q(ell, G) ~ c*exp((1-th0)*(ell+G)))
            q_right = q[-1] * math.exp((1.0 - theta0) * dG)
            # Upwind derivative -d_ell q ≈ -(q[i+1] - q[i]) / dl  (Wait: PDE is d_G q - d_ell q = ... => d_G q = +d_ell q + ...!)
            # SIGN CHECK: PDE (eqn:qlFlowPerturbed) is: d_Gamma q - d_ell q + n_dec = 2 Q P_s * q
            # => d_Gamma q = +d_ell q - n_dec + 2 Q P_s * q.
            # Characteristics: d(ell)/d(Gamma) = -1 (information moves from LARGE ell to SMALL ell!).
            # So upwind for +d_ell q is (q[i+1] - q[i]) / dl!
            dq_dl = np.empty_like(q)
            dq_dl[:-1] = (q[1:] - q[:-1]) / dl
            dq_dl[-1] = (q_right - q[-1]) / dl

            # Semi-implicit step for stiff -dec_w*q term:
            # (q_new - q)/dG + dec_w * q_new = dq_dl + 2 * Q_val * conv
            q_new = (q + dG * (dq_dl + 2.0 * Q_val * conv)) / (1.0 + dG * dec_w)
            q = np.maximum(q_new, 0.0)
            G += dG

    Gammas = np.array(Gammas)
    Qs = np.array(Qs)
    q0s = np.array(q0s)
    # Approximate analytical formula Eq. (eqn:PerturbedSolutionMain) with A_eps_exact:
    # g_approx(Gamma) = c * exp((1-theta0)*Gamma) / (1 - c*A_eps*(1 - exp(-theta0*Gamma))/theta0)
    if abs(theta0) < 1e-12:
        denom = 1.0 - c * A_eps_exact * Gammas
    else:
        denom = 1.0 - c * A_eps_exact * (1.0 - np.exp(-theta0 * Gammas)) / theta0
    with np.errstate(divide='ignore', invalid='ignore'):
        g_approx = np.where(denom > 0, c * np.exp((1.0 - theta0) * Gammas) / denom, np.inf)
    # Predicted critical Gamma_c from Eq. (eqn:FunctionalCriticalwc):
    if theta0 < c * A_eps_exact:
        arg = 1.0 - theta0 / (c * A_eps_exact)
        Gc_pred = -math.log(arg) / theta0 if abs(theta0) > 1e-12 else 1.0 / (c * A_eps_exact)
    else:
        Gc_pred = float('inf')

    # Compute numerical theta(Gamma) = 1 - d(log Q)/dGamma
    logQ = np.log(np.maximum(Qs, 1e-300))
    theta_num = 1.0 - np.gradient(logQ, Gammas)
    return {
        "theta0": theta0,
        "eps": eps,
        "A_eps_exact": A_eps_exact,
        "theta_c_approx": c * A_eps_exact,
        "Gc_approx_pred": Gc_pred,
        "Gamma_final": float(Gammas[-1]),
        "Q_final": float(Qs[-1]),
        "max_Q": float(np.max(Qs)),
        "diverged_Q_gt_1e4": bool(np.max(Qs) > 1e4),
        "Gamma_at_Q_10": float(Gammas[np.argmax(Qs > 10.0)]) if np.any(Qs > 10.0) else None,
        "Gamma_at_theta_m2": float(Gammas[np.argmax(theta_num < -2.0)]) if np.any(theta_num < -2.0) else None,
        "theta_sample_G1_G5_G10": [
            float(np.interp(g, Gammas, theta_num)) if g <= Gammas[-1] else None
            for g in [1.0, 5.0, 10.0]
        ],
        "rel_err_Q_vs_approx_G1_G5": [
            float((np.interp(g, Gammas, Qs) - np.interp(g, Gammas, g_approx)) / np.interp(g, Gammas, g_approx))
            if (g <= Gammas[-1] and np.isfinite(np.interp(g, Gammas, g_approx))) else None
            for g in [1.0, 5.0]
        ],
    }


def main():
    heur = solve_heuristic_study()
    print("\n=== Perturbed Functional Flow PDE (Eq. eqn:qlFlowPerturbed) Check ===")
    # Use eps=0.25 (so A_eps is sizable enough for threshold theta_c ~ 0.05..0.15)
    # Wait: check A_eps for eps=0.25, 0.35, 0.5 with c=0.2
    pdes = []
    for eps in [0.25, 0.4]:
        c = 0.2
        r_probe = solve_perturbed_functional_pde(0.05, c=c, eps=eps, ell_max=25.0, N_ell=500, Gamma_max=1.0, dGamma=0.05)
        tc_app = r_probe["theta_c_approx"]
        print(f"\n  eps={eps}, c={c}: A_eps_exact={r_probe['A_eps_exact']:.6f}, theta_c_approx={tc_app:.6f}")
        for frac in [0.2, 0.5, 0.7, 0.85, 0.92, 0.96, 1.05, 1.2]:
            th0 = tc_app * frac
            r = solve_perturbed_functional_pde(th0, c=c, eps=eps, ell_max=32.0, N_ell=800, Gamma_max=25.0, dGamma=0.05)
            pdes.append(r)
            print(f"    th0={th0:.5f} (frac={frac:.2f}): Gc_pred={r['Gc_approx_pred']:7.3f}, "
                  f"G(theta<-2)={str(r['Gamma_at_theta_m2']):>6}, G(Q>10)={str(r['Gamma_at_Q_10']):>6}, "
                  f"maxQ={r['max_Q']:.2e}, relErr(G=1,5)={r['rel_err_Q_vs_approx_G1_G5']}")

    out = {"heuristic": heur, "perturbed_pde": pdes}
    with open("submission/PC-006548/stage1_results.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nSaved submission/PC-006548/stage1_results.json")


if __name__ == "__main__":
    main()
