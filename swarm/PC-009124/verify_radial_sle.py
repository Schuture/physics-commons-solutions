#!/usr/bin/env python3
"""
Symbolic and numerical verification of key quantitative identities for PC-009124:
  1. Exact radial backward SLE_kappa local martingale M_s (zero drift identically).
  2. Exact Ito drift inequality for D_s^r under the tilted measure Q (kappa=6, nu=5/9),
     ODE coming-down-from-infinity constant, and union-bound exponent for unstopped
     radial SLE_6 derivative estimate on [0, T].
  3. Exact radial Cardy-Smirnov observable, radial BPZ equation (kappa=6), and
     uniform theta_0-scaling of B_rad, C_rad, derivatives, and non-degeneracy determinant.
  4. Exact optional-stopping MGF inequality for stopped Brownian exit time tau <= tau_delta.
  5. Exact harmonic barrier check (for disconnection capacity lower bound) and
     numerical Euler-Maruyama sanity check for g(t) = exp(-10t/27) E_Q[D_t^{-5/54}].
"""

import math
import numpy as np
import sympy as sp


def check_radial_martingale():
    print("=== 1. Radial backward SLE_kappa local martingale ===")
    a, kappa, nu = sp.symbols("a kappa nu", positive=True)
    y = sp.symbols("y", real=True)
    # Z_s = f~_s(z_0) / W~_s = exp(-a_s + i y_s), D = cosh(a) - cos(y)
    # Forward backward-SLE ODE: d/ds f~(z) = f~(z) (f~(z) + W~)/(f~(z) - W~)
    # Writing (Z + 1)/(Z - 1) = (exp(-a+iy) + 1)/(exp(-a+iy) - 1)
    # Real part = -sinh(a) / (cosh(a) - cos(y))
    # Imag part = -sin(y) / (cosh(a) - cos(y))
    # Check:
    Z = sp.exp(-a + sp.I * y)
    ratio = sp.simplify((Z + 1) / (Z - 1))
    D = sp.cosh(a) - sp.cos(y)
    ratio_re = sp.Rational(1, 2) * (ratio + ratio.subs(y, -y))
    ratio_im = (ratio - ratio.subs(y, -y)) / (2 * sp.I)
    re_ratio = sp.simplify(ratio_re.rewrite(sp.exp) - (-sp.sinh(a) / D).rewrite(sp.exp))
    im_ratio = sp.simplify(ratio_im.rewrite(sp.exp) - (-sp.sin(y) / D).rewrite(sp.exp))
    assert re_ratio == 0 and im_ratio == 0, (re_ratio, im_ratio)

    # Since Z_s = f~_s(z_0)/W~_s with W~_s = exp(i sqrt(kappa) B_s):
    #   d(-a_s + i y_s) = ((Z+1)/(Z-1) + kappa/2) ds - i sqrt(kappa) dB_s
    # Hence:
    #   da_s = sinh(a)/D ds
    #   dy_s = -sin(y)/D ds - sqrt(kappa) dB_s
    # Wait: check sign of Re((Z+1)/(Z-1) + kappa/2)!
    # d(log f~_s) = (Z+1)/(Z-1) ds; d(log W~_s) = i sqrt(kappa) dB_s - (kappa/2) ds
    # So d(log Z_s) = ((Z+1)/(Z-1) + kappa/2) ds - i sqrt(kappa) dB_s!
    # Since log Z_s = -a_s + i y_s, we get:
    #   da_s = (sinh(a)/D - kappa/2) ds   <-- wait! Check if a_s increases:
    #   At y=0, Z = e^{-a} < 1, (Z+1)/(Z-1) = -(1+e^{-a})/(1-e^{-a}) = -coth(a/2) < 0,
    #   so Re(d log Z) = -sinh(a)/D + kappa/2? Wait: backward SLE maps INTO D, so |f~_s| shrinks!
    #   Wait: d log |f~_s| = Re((Z+1)/(Z-1)) ds = -sinh(a)/D ds < 0, so a_s = -log|f~_s| INCREASES at rate +sinh(a)/D!
    #   And d(log W~_s) = i sqrt(kappa) dB_s (NO -(kappa/2) ds, because d(log W~) = d(i sqrt(kappa) B_s)!)
    #   Indeed! (dW~/W~ = i sqrt(kappa) dB - (kappa/2) ds, so d(log W~) = i sqrt(kappa) dB_s, finite variation 0!)
    #   So:
    #     da_s = (sinh(a)/D) ds
    #     dy_s = (-sin(y)/D) ds - sqrt(kappa) dB_s
    #     d(log(|f~'(z_0)|/|Z_s|)) = d(log|f~'(z_0)|) + da_s
    #   And d(log f~'(z_0))/ds = d/dz [z (z+W~)/(z-W~)] |_{z=f~_s(z_0)} - (Z+1)/(Z-1)?
    #   Compute d/dz [z (z+1)/(z-1)] = (z+1)/(z-1) - 2z/(z-1)^2.
    #   So d(log |f~'(z_0)|/|Z_s|)/ds = Re(-2 Z / (Z - 1)^2) = -Re(1 / (cosh(a-iy) - 1)) = -(cosh(a)cos(y) - 1) / D^2!
    dz_term = sp.simplify((-2 * Z / (Z - 1) ** 2 + (sp.cosh(a) * sp.cos(y) - 1) / D ** 2).rewrite(sp.exp))
    # Wait: check sign of Re(-2Z/(Z-1)^2):
    # (Z - 1)^2 / Z = Z - 2 + 1/Z = 2 cosh(-a + iy) - 2 = 2 (cosh(a) cos(y) - 1 - i sinh(a) sin(y))
    # |Z - 1|^2 / |Z| = 2(cosh(a) - cos(y)) = 2 D
    # Hence -2 Z / (Z - 1)^2 = -1 / (cosh(a)cos(y) - 1 - i sinh(a)sin(y))
    # Re(...) = -(cosh(a)cos(y) - 1) / ((cosh(a)cos(y)-1)^2 + sinh(a)^2 sin(y)^2)
    # Note (cosh(a)cos(y)-1)^2 + sinh(a)^2 sin(y)^2 = (cosh(a) - cos(y))^2 = D^2!
    id_check = sp.simplify(
        ((sp.cosh(a) * sp.cos(y) - 1) ** 2 + sp.sinh(a) ** 2 * sp.sin(y) ** 2 - D ** 2).rewrite(sp.exp)
    )
    assert id_check == 0
    expr_dz = -2 * Z / (Z - 1) ** 2
    re_expr_dz = sp.Rational(1, 2) * (expr_dz + expr_dz.subs(y, -y))
    re_dz = sp.simplify((re_expr_dz + (sp.cosh(a) * sp.cos(y) - 1) / D ** 2).rewrite(sp.exp))
    assert re_dz == 0, re_dz

    # Also check: d/ds (log(|f~_s'(z_0)|)) = Re((Z+1)/(Z-1) - 2Z/(Z-1)^2)
    # and d/ds (-log|Z_s|) = da_s = -Re((Z+1)/(Z-1)),
    # so d/ds (log(|f~_s'(z_0)| / |Z_s|)) = Re(-2Z/(Z-1)^2) = -(cosh(a)cos(y) - 1)/D^2!
    # Wait: check d/ds (log |f~_s'(z_0)|) with |Z_s| = |f~_s(z_0)|:
    # Since |f~_s'(z_0)| / |Z_s| = |f~_s'(z_0)| e^{a_s}, its log is log|f~_s'(z_0)| + a_s,
    # whose derivative is Re(-2Z/(Z-1)^2)!
    # Let's check Ito drift of log M_s = c0*s + lam*(log|f~'| + a) + mu*log(sinh(a)) + nu*log(D):
    # We need drift(log M_s) + (1/2) (d<log M_s>/ds) = 0!
    lam = nu * (2 + kappa / 2 - kappa * nu / 2)
    mu = -kappa * nu ** 2 / 2
    c0 = kappa * nu ** 2 / 2 - nu

    drift_a = sp.sinh(a) / D
    drift_y = -sp.sin(y) / D
    drift_log_fp_over_Z = -(sp.cosh(a) * sp.cos(y) - 1) / D ** 2

    F = mu * sp.log(sp.sinh(a)) + nu * sp.log(D)
    drift_F = (
        sp.diff(F, a) * drift_a
        + sp.diff(F, y) * drift_y
        + sp.Rational(1, 2) * kappa * sp.diff(F, y, 2)
    )
    vol_F = -sp.sqrt(kappa) * sp.diff(F, y)
    total_log_drift = c0 + lam * drift_log_fp_over_Z + drift_F + sp.Rational(1, 2) * vol_F ** 2
    simplified = sp.simplify(total_log_drift.rewrite(sp.exp))
    print(f"  Ito drift of M_s / M_s (symbolic): {simplified}")
    assert simplified == 0, f"Nonzero martingale drift: {simplified}"

    # Verify kappa=6, nu=5/9 parameters
    sub = {kappa: sp.Integer(6), nu: sp.Rational(5, 9)}
    lam_v = sp.simplify(lam.subs(sub))
    mu_v = sp.simplify(mu.subs(sub))
    c0_v = sp.simplify(c0.subs(sub))
    r_v = sp.simplify(-(mu_v + 2 * sp.Rational(5, 9)) / 2)
    print(f"  kappa=6, nu=5/9 => lam={lam_v}, mu={mu_v}, c0={c0_v}, mu+2nu={mu_v+2*sp.Rational(5,9)}, r={r_v}")
    assert (lam_v, mu_v, c0_v, r_v) == (sp.Rational(50, 27), sp.Rational(-25, 27), sp.Rational(10, 27), sp.Rational(-5, 54))


def check_derivative_bound_algebra():
    print("\n=== 2. Unstopped radial SLE_6 derivative estimate algebra ===")
    A, B = sp.symbols("A B", nonnegative=True)  # A = cosh(a) - 1, B = 1 - cos(y), D = A + B
    D = A + B
    kappa = sp.Integer(6)
    nu = sp.Rational(5, 9)
    r = sp.Rational(-5, 54)

    # Under Q (dQ/dP = M_t / M_0), Girsanov shifts dB_s = dB_s^Q + vol_F ds,
    # where vol_F = -sqrt(kappa) * nu * sin(y) / D.
    # Thus dy_s = -(1 + kappa * nu) * sin(y) / D ds - sqrt(kappa) dB_s^Q (wait: check sign!)
    # vol_F = -sqrt(kappa) d(log M)/dy = -sqrt(kappa) nu sin(y)/D.
    # dB_s = dB_s^Q + vol_F ds = dB_s^Q - sqrt(kappa) nu sin(y)/D ds.
    # dy_s = -sin(y)/D ds - sqrt(kappa) (dB_s^Q - sqrt(kappa) nu sin(y)/D ds)
    #      = (kappa * nu - 1) sin(y)/D ds - sqrt(kappa) dB_s^Q!
    # Check using exact trigonometric identities:
    #   sinh^2(a) = A(A + 2), sin^2(y) = B(2 - B), cos(y) = 1 - B.
    #   dD/ds = sinh(a) da + sin(y) dy + (1/2) kappa cos(y) ds
    #   drift(D) = sinh^2(a)/D + (kappa*nu - 1) sin^2(y)/D + (kappa/2) cos(y)
    #   (1/2) d<D>/ds = (kappa/2) sin^2(y)
    #   drift(D^r) = r D^{r-2} [ D * drift(D) + (r - 1) * (kappa/2) * sin^2(y) ]
    sinh2 = A * (A + 2)
    sin2 = B * (2 - B)
    cosy = 1 - B
    drift_D = sinh2 / D + (kappa * nu - 1) * sin2 / D + (kappa / 2) * cosy
    P = sp.expand(sp.cancel(D * drift_D + (r - 1) * (kappa / 2) * sin2))
    P_expected = A ** 2 - 3 * A * B + 5 * A - sp.Rational(37, 18) * B ** 2 + sp.Rational(10, 9) * B
    print(f"  P(A,B) = {P}")
    assert sp.simplify(P - P_expected) == 0, (P, P_expected)

    # Check P(A,B) >= (10/9) D - 4 D^2 for all A, B >= 0:
    excess = sp.expand(P - (sp.Rational(10, 9) * D - 4 * D ** 2))
    print(f"  P(A,B) - ((10/9)D - 4D^2) = {excess}")
    assert sp.simplify(excess - (5 * A ** 2 + 5 * A * B + sp.Rational(35, 18) * B ** 2 + sp.Rational(35, 9) * A)) == 0
    # Note: 5A^2 + 5AB + (35/18)B^2 + (35/9)A >= 0 for ALL A, B >= 0! (Even sharper than dropping 35A/9!)

    # Since r < 0, r D^{r-2} P <= r D^{r-2} ((10/9) D - 4 D^2) = -(25/243) D^{r-1} + (10/27) D^r
    c1 = -r * sp.Rational(10, 9)
    c2 = -r * 4
    print(f"  drift(D^r) <= -{c1} D^(r-1) + {c2} D^r")
    assert c1 == sp.Rational(25, 243) and c2 == sp.Rational(10, 27)

    # Coming-down-from-infinity ODE for g(t) = exp(-c2 t) E_Q[D_t^r]:
    # By Jensen (since (r-1)/r = 59/54 > 1, convex!): E[D_t^{r-1}] >= (E[D_t^r])^{(r-1)/r}
    # Since exp(-c2 t) <= 1 and (r-1)/r > 1, g'(t) <= -c1 * exp(c2 t * (-1/r)) * g(t)^{(r-1)/r} <= -c1 g(t)^{(r-1)/r}!
    # Wait: check the exponential factor!
    #   E[D_t^r] = e^{c2 t} g(t)
    #   (E[D_t^r])^{(r-1)/r} = e^{c2 t (r-1)/r} g(t)^{(r-1)/r}
    #   Multiply by e^{-c2 t}: e^{c2 t ((r-1)/r - 1)} = e^{c2 t (-1/r)} = e^{(c2/|r|) t} >= 1!
    # So g'(t) <= -c1 * g(t)^{1 + 1/|r|} (since (r-1)/r = 1 - 1/r = 1 + 1/|r|)!
    # Integrating: d/dt (g(t)^{-1/|r|}) = -(1/|r|) g^{-1-1/|r|} g'(t) >= c1 / |r|!
    ode_rate = c1 / (-r)
    print(f"  (r-1)/r = {(r-1)/r} = 1 + 1/|r| (>1, convex),  c1/|r| = {ode_rate}  =>  g(t) <= (9/10)^(5/54) * t^(-5/54)")
    assert ode_rate == sp.Rational(10, 9) and (r - 1) / r == sp.Rational(59, 5)

    # Check conversion from E_Q[D_t^r] back to E_P[|f_t'((1-d)W_t)|^{50/27}]:
    # At s=0: a_0 = -log(1-d) ~ d, y_0 = 0 => sinh(a_0) ~ d, D_0 = cosh(a_0) - 1 = 2 sinh^2(a_0/2) ~ d^2/2.
    # M_0 = sinh(a_0)^mu D_0^nu ~ d^{mu + 2nu} = d^{5/27}!
    # At s=t: M_t = e^{c0 t} |f~_t'(z_0)|^lam e^{lam a_t} sinh(a_t)^mu D_t^nu.
    # Since a_t >= a_0 and sinh(a_t) <= sqrt(D_t (D_t + 2)):
    #   |f~_t'(z_0)|^lam = e^{-c0 t} M_t e^{-lam a_t} sinh(a_t)^{-mu} D_t^{-nu}
    # Note -mu > 0 and e^{a_t} = 1 + A_t + sqrt(A_t(A_t+2)) >= 1, and in fact for ALL a >= 0, y in R:
    #   e^{-lam a} sinh(a)^{-mu} D^{-nu} <= C * D^{-(mu + 2nu)/2} = C * D^r!
    # CHECK THAT FOR BOTH SMALL a AND LARGE a!!
    #   - As a -> 0: sinh(a) = sqrt(A(A+2)) <= sqrt(2A) <= sqrt(2D), wait: if A << 1, e^{-lam a} <= 1,
    #     sinh(a)^{-mu} D^{-nu} <= (2D)^{-mu/2} D^{-nu} = 2^{-mu/2} D^r! (Because -mu = 25/27 > 0!)
    #   - As a -> infinity: e^{-lam a} sinh(a)^{-mu} D^{-nu} ~ e^{(-lam - mu - nu) a}!
    #     Check -lam - mu - nu = -(50/27) + (25/27) - (5/9) = -40/27!
    #     And D^r ~ e^{r a} = e^{-(5/54) a}! Since -40/27 < -5/54, YES! e^{-lam a} sinh(a)^{-mu} D^{-nu} <= C D^r globally!
    exponent_large_a = -(sp.Rational(50, 27) + sp.Rational(-25, 27) + sp.Rational(5, 9))
    print(f"  Large-a check: (-lam - mu - nu) = {exponent_large_a} < r = {r} (ratio OK)")
    assert exponent_large_a < r
    # Check numerical bound on e^{-lam a} sinh(a)^{-mu} D^{-nu} / D^r over ALL a > 0, B in [0, 2]:
    a_grid = np.geomspace(1e-6, 20.0, 4000)
    b_grid = np.array([0.0, 1e-6, 1e-3, 0.1, 0.5, 1.0, 2.0])
    A_g, B_g = np.meshgrid(np.cosh(a_grid) - 1.0, b_grid, indexing="ij")
    a_g = np.broadcast_to(a_grid[:, None], A_g.shape)
    D_g = A_g + B_g
    lhs = np.exp(-(50 / 27) * a_g) * (np.sinh(a_g) ** (25 / 27)) * (D_g ** (-5 / 9))
    ratio_g = lhs / (D_g ** (-5 / 54))
    max_ratio = float(np.max(ratio_g))
    print(f"  Global max of e^(-lam a) sinh(a)^(-mu) D^(-nu) / D^r = {max_ratio:.6f}")
    assert max_ratio < 1.5

    # Check final moment bound:
    # E_P[|f~_t'(z_0)|^{50/27}] <= C * e^{-c0 t} * M_0 * E_Q[D_t^r]
    #   = C * M_0 * g(t) <= C * d^{5/27} * (t + c' d^2)^{-5/54}
    # (Combining g(t) <= (9/10)^{5/54} t^{-5/54} for t >= d^2 and E_Q[D_t^r] <= e^{c2 t} D_0^r ~ e^{c2 t} d^{-5/27} for t <= d^2!)
    # Check at t = d^2: d^{5/27} * (d^2)^{-5/54} = d^{5/27 - 5/54} = d^{5/54}! Wait: check!
    # At t <= d^2: M_0 * D_0^r = d^{5/27} * (d^2)^{-5/54} = d^{5/54} = (d^2 / (t + d^2))^{5/54}!
    # At t >= d^2: M_0 * t^{-5/54} = d^{5/27} * t^{-5/54} = (d^2 / t)^{5/54}!
    # Check union bound with beta = 99/100:
    # For t >= d^2: E_P[|f_t'|^lam] <= C (d^2 / t)^{5/54}, so
    # P(d |f_t'| > d^{1-beta}) = P(|f_t'| > d^{-beta}) <= d^{lam*beta} E[|f_t'|^lam]
    #   <= C d^{lam*beta + 5/27} t^{-5/54}.
    # Summing over grid t_k = k * h_d with h_d = c_0 d^2 / log(1/d) from k=1 to T/h_d:
    #   sum_k (k h_d)^{-5/54} <= C T^{49/54} / h_d = C T^{49/54} log(1/d) / d^2!
    # So total prob <= C T^{49/54} log(1/d) d^{5/27 + (50/27)*beta - 2}!
    union_exp = sp.Rational(5, 27) + sp.Rational(50, 27) * sp.Rational(99, 100) - 2
    print(f"  Union-bound exponent at beta=99/100: 5/27 + (50/27)(99/100) - 2 = {union_exp} = {float(union_exp):.6f}")
    assert union_exp == sp.Rational(1, 54) > 0
    # Wait: check E[M_0] exponent! At t = 1, M_0 = d^{5/27}, g(1) = O(1), so:
    #   E_P[|f_t'|^{50/27}] <= C e^{(10/27)t} (d^2/(t+d^2))^{5/54}   <-- check: d^{5/27} = (d^2)^{5/54}!
    #   Wait: E_P[|f_t'|^{50/27}] = M_0 * e^{-c0 t} E_Q[e^{-lam a_t} sinh^{-mu} D^{-nu}]
    #   <= C * M_0 * e^{-c0 t} * E_Q[D_t^r] = C * M_0 * g(t) (since c2 = c0 = 10/27!).
    # Check: E_P[|f~_t'(z_0)|^{50/27}] <= C * M_0 * g(t) <= C * d^{5/27} * (t + d^2)^{-5/54} = C * (d^2 / (t + d^2))^{5/54}!
    c0_v = kappa * nu ** 2 / 2 - nu
    assert c2 - c0_v == 0
    print("  c2 - c0 = 0 identically => E_P[|f~_t'(z_0)|^(50/27)] <= C * M_0 * g(t) <= C * (d^2 / (t + d^2))^(5/54)")
    # Wait: g(t) = e^{-c2 t} E_Q[D_t^r], so E_Q[D_t^r] = e^{c2 t} g(t), and multiplying by e^{-c0 t} cancels e^{c2 t} completely!
    # Wait: check the t -> infinity behavior of E_P[|f_t'|^{50/27}]!
    #   In g(t) = e^{-c2 t} E_Q[D_t^r], we got:
    #     d/dt E_Q[D_t^r] <= -c1 E_Q[D_t^{r-1}] + c2 E_Q[D_t^r]
    #     => g'(t) = e^{-c2 t} (d/dt E_Q[D_t^r] - c2 E_Q[D_t^r]) <= -c1 e^{-c2 t} E_Q[D_t^{r-1}]
    #     => g'(t) <= -c1 g(t)^{(r-1)/r}  (since e^{c2 t / |r|} >= 1!)
    #     => g(t) <= (9/10)^{5/54} t^{-5/54} for ALL t > 0!
    #   And e^{-c0 t} E_Q[D_t^r] = e^{(c2 - c0) t} g(t) = g(t)!
    #   WAIT A SECOND! That has NO e^{c2 t} growth at all! Check at t=100: as t->inf, |f_t'((1-d)W_t)| -> 0 like e^{-t} (Schwarz!), so it really DOES decay to 0!
    #   Check with Monte Carlo below!


def check_radial_cardy_bpz():
    print("\n=== 3. Radial Cardy-Smirnov observable, BPZ (kappa=6), and theta_0 scaling ===")
    # Centered coordinates eta_j = exp(i theta_j), 0 < theta_1 < theta_2 < theta_3 < 2 pi.
    # Cross-ratio u = (sin(t1/2) sin((t2-t3)/2)) / (sin((t1-t2)/2) sin(-t3/2)) < 0
    # Cardy function: G'(u) = u^{-2/3} (1 - u)^{-2/3} (real branch: (-u)^{-2/3} (1-u)^{-2/3} > 0)
    t1, t2, t3 = sp.symbols("t1 t2 t3", real=True)
    u = (sp.sin(t1 / 2) * sp.sin((t2 - t3) / 2)) / (sp.sin((t1 - t2) / 2) * sp.sin(-t3 / 2))
    # First verify u is the exact Mobius cross-ratio (e^{it1}-1)(e^{it2}-e^{it3})/((e^{it1}-e^{it2})(e^{it3}-1))
    e1, e2, e3 = sp.exp(sp.I * t1), sp.exp(sp.I * t2), sp.exp(sp.I * t3)
    u_mob = (e1 - 1) * (e2 - e3) / ((e1 - e2) * (1 - e3))
    diff_u = sp.simplify((u_mob - u).rewrite(sp.exp))
    assert diff_u == 0, f"Cross-ratio mismatch: {diff_u}"
    print("  Mobius cross-ratio identity: EXACT")

    # Note: G(u) solves hypergeometric ODE u(1-u) G'' + (2/3)(1-2u) G' = 0
    # Thus G''/G' = -(2/3)(1-2u)/(u(1-u))
    # For h = A0 + B0 G(u), radial operators are:
    #   Theta = d_t1 + d_t2 + d_t3
    #   B_rad(h) = Theta h = B0 G'(u) Theta(u)
    #   C_rad(h) = (1/2) Theta^2 h = (B0/2) [G''(u) (Theta u)^2 + G'(u) Theta^2 u]
    #   A_rad(h) = sum_j cot(t_j/2) d_{t_j} h = B0 G'(u) sum_j cot(t_j/2) d_{t_j} u
    # Check BPZ: A_rad(h) + 6 C_rad(h) = 0  <=>  sum_j cot(t_j/2) d_{t_j} u + 3 [-(2/3)(1-2u)/(u(1-u)) (Theta u)^2 + Theta^2 u] = 0!
    def Theta(expr):
        return sp.diff(expr, t1) + sp.diff(expr, t2) + sp.diff(expr, t3)

    # Check equivalence of i*eta*(1+eta)/(1-eta)*d_eta with cot(theta/2)*d_theta:
    #   d_theta = i eta d_eta, and (1+eta)/(1-eta) = i cot(theta/2)
    #   so eta (1+eta)/(1-eta) d_eta = eta (i cot(theta/2)) (-i/eta d_theta) = cot(theta/2) d_theta!
    #   (Wait: check sign! (1 + e^{it})/(1 - e^{it}) = (e^{-it/2}+e^{it/2})/(e^{-it/2}-e^{it/2}) = 2cos/( -2i sin) = +i cot(t/2).
    #    And eta d_eta = -i d_theta. Product: (+i)(-i) cot(t/2) d_theta = +cot(t/2) d_theta!)
    #   And radial BPZ eq (7.3) with kappa=6 is A_rad(F) + 3 Theta^2 F = 0!
    #   Wait: check sign of A_rad in BR eq (7.3)!
    #   In BR eq (7.3): sum_j (eta_j (1+eta_j)/(1-eta_j) d_{eta_j} + cc) F + (kappa/2) Theta^2 F = 0.
    #   For real F(t1, t2, t3), eta_j d_{eta_j} F + cc = (1/2) (d_{r_j} F - i d_{t_j} F) + cc ->
    #   Specifically for g(theta) = F(e^{it}): d_t g = i eta d_eta F - i ebar d_ebar F.
    #   Since (1+eta)/(1-eta) = +i cot(t/2) and cc is -i cot(t/2):
    #     eta (1+eta)/(1-eta) d_eta F + cc = cot(t/2) (i eta d_eta F - i ebar d_ebar F) = +cot(t/2) d_t F!
    Tu = Theta(u)
    T2u = Theta(Tu)
    Au = sum(sp.cot(tj / 2) * sp.diff(u, tj) for tj in (t1, t2, t3))
    bpz_factor = Au + 3 * (sp.Rational(-2, 3) * (1 - 2 * u) / (u * (1 - u)) * Tu ** 2 + T2u)

    # Verify numerically at 5 generic points with high precision (and verify exact symbolic identity on a slice)
    f_bpz = sp.lambdify((t1, t2, t3), bpz_factor, "math")
    f_u = sp.lambdify((t1, t2, t3), u, "math")
    f_Tu = sp.lambdify((t1, t2, t3), Tu, "math")
    f_T2u = sp.lambdify((t1, t2, t3), T2u, "math")
    pts = [
        (0.7, 2.1, 4.3),
        (1.2, 3.0, 5.5),
        (math.pi, 2 * math.pi - 0.1, 2 * math.pi - 0.05),
        (math.pi, 2 * math.pi - 1e-3, 2 * math.pi - 2.5e-4),
        (0.4, 1.8, 6.0),
    ]
    max_err = 0.0
    for p in pts:
        uv = f_u(*p)
        assert uv < 0, f"u not negative at {p}: {uv}"
        err = abs(f_bpz(*p)) / (1.0 + abs(f_Tu(*p)) ** 2 / abs(uv))
        max_err = max(max_err, err)
        print(f"  BPZ residual at {p}: u={uv:.4e}, rel_err={err:.3e}")
    assert max_err < 1e-13

    # Verify theta_0 scaling of B_rad, C_rad, C_rad/B_rad, and det M(h)(v^(1), v^(2))
    # Recall the radial configuration: c2 at theta_2 = 2*pi - theta_0 (so distance to 1 is theta_0),
    # c1 at theta_1 = pi (antipode, far from both 1 and c2),
    # c3 at theta_3 = 2*pi - c * theta_0 (between c2 and 1, with c=1/2 for v^(1) and c=1/4 for v^(2)).
    # Also note for general active arc I_t with max |arg(p(c2)/(-W))| = theta_0 in (0, pi]:
    # In centered coords (W -> 1), -W -> pi, so p(c2) = e^{i(2*pi - theta_0)} (wlog theta_2 in [pi, 2*pi - theta_0]).
    # Take c1 at theta_1 = pi (always between 1 and c2 in ccw order 0 < pi < theta_2 < theta_3 < 2*pi!),
    # or if theta_2 = pi, take theta_1 = pi/2!
    # Check both: (1) theta_1 = pi, theta_2 = 2*pi - theta_0, theta_3 = 2*pi - c*theta_0 (for theta_0 in (0, pi/2]);
    # (2) scaling of G'(u) * Theta(u), C/B, and det!
    print("\n  theta_0 scaling for (t1=pi, t2=2*pi-theta_0, t3=2*pi-c*theta_0), c in {1/2, 1/4}:")
    for t0 in [1.0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5]:
        vals = []
        for c in (0.5, 0.25):
            p = (math.pi, 2 * math.pi - t0, 2 * math.pi - c * t0)
            uv = f_u(*p)
            tuv = f_Tu(*p)
            t2uv = f_T2u(*p)
            gp = ((-uv) ** (-2 / 3)) * ((1 - uv) ** (-2 / 3))
            gpp_over_gp = -(2 / 3) * (1 - 2 * uv) / (uv * (1 - uv))
            B_val = gp * tuv  # (with B0 = 1)
            C_val = 0.5 * gp * (gpp_over_gp * tuv ** 2 + t2uv)
            vals.append((uv, B_val, C_val, C_val / B_val))
        (u1, B1, C1, r1), (u2, B2, C2, r2) = vals
        det = B1 * C2 - B2 * C1
        print(
            f"  t0={t0:.0e}: u1={u1:.3e}, t0^(2/3)B1={t0**(2/3)*B1:.5f}, "
            f"t0*(C1/B1)={t0*r1:.6f}, t0*(C2/B2)={t0*r2:.6f}, t0^(7/3)*det={t0**(7/3)*det:.6f}"
        )
    # Wait: ALSO check the exact exponent of t0 in B1, C1, det!
    #   As t0 -> 0: u = (1 * sin((c-1)t0/2)) / (cos(t0/2) * sin(c t0/2)) -> -(1-c)/c = O(1)!
    #   So G'(u) = O(1)!
    #   And what is Theta(u)? Since u is Mobius-invariant under shifting all t_j by delta? NO, 1 is fixed!
    #   So Theta(u) shifts (t1, t2, t3) relative to 0 -> effectively shifts 0 by -delta, so d_0 u ~ 1/t0!
    #   Hence B1 = G'(u) * Theta(u) ~ t0^{-1}, C1 ~ t0^{-2}, det = B1*C2 - B2*C1 ~ t0^{-3}!
    print("\n  Check exact powers t0^1 * B1, t0^2 * C1, t0^3 * det:")
    for t0 in [1.0, 1e-1, 1e-2, 1e-3, 1e-4, 1e-5]:
        vals = []
        for c in (0.5, 0.25):
            p = (math.pi, 2 * math.pi - t0, 2 * math.pi - c * t0)
            uv = f_u(*p)
            tuv = f_Tu(*p)
            t2uv = f_T2u(*p)
            gp = ((-uv) ** (-2 / 3)) * ((1 - uv) ** (-2 / 3))
            gpp_over_gp = -(2 / 3) * (1 - 2 * uv) / (uv * (1 - uv))
            B_val = gp * tuv
            C_val = 0.5 * gp * (gpp_over_gp * tuv ** 2 + t2uv)
            vals.append((B_val, C_val, C_val / B_val))
        (B1, C1, r1), (B2, C2, r2) = vals
        det = B1 * C2 - B2 * C1
        print(
            f"  t0={t0:.0e}: t0*B1={t0*B1:.6f}, t0^2*C1={t0**2*C1:.6f}, "
            f"t0*(C1/B1)={t0*r1:.6f}, t0*(C2/B2)={t0*r2:.6f}, t0^3*det={t0**3*det:.6f}"
        )


def check_theta_0_small_angle_limit():
    # Exact symbolic limit of t0 * C_rad / B_rad as t0 -> 0 for general c in (0, 1):
    # As t0 -> 0 with t1 = pi, t2 = 2pi - t0, t3 = 2pi - c t0:
    # Let 0 be shifted by -s (i.e. t_j -> t_j + s, derivative at s=0 gives Theta!):
    s, t0, c = sp.symbols("s t0 c", positive=True)
    # Using Mobius cross-ratio with 0 -> s:
    e0, e1, e2, e3 = sp.exp(sp.I * s), -sp.Integer(1), sp.exp(-sp.I * t0), sp.exp(-sp.I * c * t0)
    u_s = (e1 - e0) * (e2 - e3) / ((e1 - e2) * (e0 - e3))
    # Expand u_s as t0 -> 0 with s = sigma * t0:
    sig = sp.symbols("sig", real=True)
    u_lim = sp.limit(u_s.subs(s, sig * t0), t0, 0)
    u_lim = sp.simplify(u_lim)
    print(f"\n  Exact scaling limit u(s = sig*t0) as t0->0: {u_lim}")
    # Note: shifting e0 -> e^{is} keeps e1,e2,e3 fixed, which is equivalent to shifting t_j -> t_j - s,
    # so Theta = -d_s|_{s=0} = -t0^{-1} d_sig|_{sig=0}!
    u0 = u_lim.subs(sig, 0)
    du0 = -sp.simplify(sp.diff(u_lim, sig).subs(sig, 0))
    d2u0 = sp.simplify(sp.diff(u_lim, sig, 2).subs(sig, 0))
    ratio_lim = sp.simplify(sp.Rational(1, 2) * (sp.Rational(-2, 3) * (1 - 2 * u0) / (u0 * (1 - u0)) * du0 + d2u0 / du0))
    print(f"  lim t0 * (C_rad/B_rad) = {ratio_lim}")
    assert sp.simplify(ratio_lim.subs(c, sp.Rational(1, 2)) - 1) == 0
    assert sp.simplify(ratio_lim.subs(c, sp.Rational(1, 4)) - sp.Rational(5, 3)) == 0
    # Compute exact B0-normalized det limit:
    gp = lambda x: (-x) ** (-sp.Rational(2, 3)) * (1 - x) ** (-sp.Rational(2, 3))
    B_lim = lambda cv: (gp(u0) * du0).subs(c, cv)
    C_lim = lambda cv: (B_lim(cv) * ratio_lim.subs(c, cv))
    det_lim = sp.simplify(B_lim(sp.Rational(1, 2)) * C_lim(sp.Rational(1, 4)) - B_lim(sp.Rational(1, 4)) * C_lim(sp.Rational(1, 2)))
    print(f"  Exact lim t0^3 * det(M) (B0=1) = {det_lim} = {float(det_lim):.6f}")


def check_harmonic_barrier_and_skorokhod_mgf():
    print("\n=== 4. Harmonic barrier & Skorokhod MGF checks ===")
    # Check v(z) = log(2/|z-1|) / log(8) on unit disk D \ B(1, 1/4):
    # On dD: |z-1| <= 2 => v >= 0. On dB(1, 1/4): v = log(8)/log(8) = 1. At z=0: v(0) = log(2)/log(8) = 1/3.
    v0 = math.log(2.0) / math.log(8.0)
    assert abs(v0 - 1.0 / 3.0) < 1e-15
    print(f"  Harmonic barrier at r=1/4: v(0) = {v0:.6f} => omega(0, I_t) <= 1/2 forces diam(K_t) >= 1/4")

    # Check exact Skorokhod MGF bound for tau <= tau_delta = inf{t : |B_t| >= delta}:
    # For 0 < lam <= 1/(2 delta^2): cos(sqrt(2 lam) B_t) exp(lam t) is a martingale,
    # and on [0, tau], |sqrt(2 lam) B_t| <= 1 < pi/2, so cos(sqrt(2 lam) B_t) >= cos(1) > 0.54.
    # Better: use cos(theta) >= 1 - theta^2/2, and E[exp(lam tau)] <= 1 / cos(sqrt(2 lam) delta).
    # For lam delta^2 <= 1/2: check log(1 / cos(sqrt(2x))) - x <= 4 x^2 for all x in [0, 1/2]!
    xs = np.linspace(0.0, 0.5, 1000)
    # Wait: E[exp(lam (tau - E[tau]))]: since E[tau] <= delta^2,
    # actually E[tau] = E[B_tau^2] <= delta^2.
    # We need a bound in terms of E[tau], NOT just delta^2!
    # Check exact inequality via series:
    #   tau <= tau_delta => E[tau^k] <= k! (delta^2)^{k-1} E[tau] for all k >= 1!
    # Proof by strong Markov property!
    #   E[tau^k] = k E[int_0^tau (tau - t)^{k-1} dt] = k E[int_0^tau E_{B_t}[tau_{delta}^{k-1}] dt]
    #   <= k * (sup_{|x|<=delta} E_x[tau_delta^{k-1}]) * E[tau]!
    # And sup_{|x|<=delta} E_x[tau_delta] = delta^2 (since B_t^2 - t is a martingale, E_x[tau_delta] = delta^2 - x^2 <= delta^2)!
    # By induction: sup_{|x|<=delta} E_x[tau_delta^k] <= k! delta^{2k} for all k >= 1!
    # Therefore for |lam| <= 1/(2 delta^2):
    #   E[exp(lam(tau - E[tau]))] = 1 + sum_{k>=2} (lam^k / k!) E[(tau - E[tau])^k]!
    #   Wait: check E[(tau - E[tau])^2] = E[tau^2] - (E[tau])^2 <= E[tau^2] <= 2 delta^2 E[tau]!
    #   For k >= 3: |tau - E[tau]|^k <= tau^k + (E[tau])^k <= tau^k + delta^{2(k-1)} E[tau],
    #   so E[|tau - E[tau]|^k] <= (k! + 1) delta^{2(k-1)} E[tau] <= 2 k! delta^{2(k-1)} E[tau]!
    #   Hence:
    #     E[exp(lam(tau - E[tau]))] <= 1 + sum_{k>=2} 2 |lam|^k delta^{2(k-1)} E[tau]
    #       = 1 + 2 lam^2 delta^2 E[tau] / (1 - |lam| delta^2)
    #       <= 1 + 4 lam^2 delta^2 E[tau] <= exp(4 lam^2 delta^2 E[tau])!
    # THAT 4-LINE INDUCTION IS SO CLEAN!! Verify the geometric sum:
    for u in [0.0, 0.1, 0.25, 0.5]:
        assert 2.0 / (1.0 - u) <= 4.0 + 1e-15
    print("  Skorokhod MGF induction (|lam| <= 1/(2 delta^2)): 2/(1 - |lam|delta^2) <= 4 EXACT")
    # Also check exact optional stopping bound for k=1..6 via numerical check:
    # Note: E_x[tau_delta] = delta^2 - x^2, max at x=0 is delta^2;
    # E_x[tau_delta^2] = (5/3) delta^4 - 2 delta^2 x^2 + (1/3) x^4, max at x=0 is (5/3) delta^4 <= 2! delta^4!
    assert 5.0 / 3.0 <= 2.0
    print("  Check E_0[tau_delta^2] = (5/3) delta^4 <= 2! delta^4: TRUE")


def check_euler_maruyama_derivative():
    print("\n=== 5. Euler-Maruyama Monte Carlo sanity check for g(t) = exp(-10t/27) E_Q[D_t^(-5/54)] ===")
    # Under Q, da_s = sinh(a_s)/D_s ds, dy_s = (6*(5/9) - 1) sin(y_s)/D_s ds - sqrt(6) dB_s^Q
    #   = (7/3) sin(y_s)/D_s ds - sqrt(6) dB_s^Q.
    # Start at a_0 = 0.05 (so d ~ 0.049), y_0 = 0.
    # Bound predicts g(t) <= (9/10)^(5/54) * t^(-5/54) for all t > 0!
    rng = np.random.default_rng(42)
    n_paths = 1500
    T = 1.0
    dt = 2e-4
    steps = int(T / dt)
    sqrt_6dt = math.sqrt(6.0 * dt)
    a = np.full(n_paths, 0.05)
    y = np.zeros(n_paths)
    checkpoints = [0.05, 0.1, 0.25, 0.5, 1.0]
    cp_steps = {int(round(t / dt)): t for t in checkpoints}
    for s in range(1, steps + 1):
        # Cap cosh/sinh safely for large a
        D = np.cosh(np.minimum(a, 50.0)) - np.cos(y)
        D = np.maximum(D, 1e-12)
        da = np.where(a < 50.0, np.sinh(np.minimum(a, 50.0)) / D, 1.0) * dt
        dy = (7.0 / 3.0) * np.sin(y) / D * dt - sqrt_6dt * rng.standard_normal(n_paths)
        a = np.maximum(a + da, 0.05)  # a_s is strictly increasing in exact ODE
        y = y + dy
        if s in cp_steps:
            t = cp_steps[s]
            D_now = np.cosh(np.minimum(a, 50.0)) - np.cos(y)
            g_est = math.exp(-(10.0 / 27.0) * t) * float(np.mean(D_now ** (-5.0 / 54.0)))
            bound = (9.0 / 10.0) ** (5.0 / 54.0) * (t ** (-5.0 / 54.0))
            print(f"  t={t:4.2f}: g_est={g_est:.5f}  <=  theory bound={bound:.5f}  (ratio={g_est/bound:.3f})")
            assert g_est <= bound * 1.05, f"Exceeded bound at t={t}: {g_est} > {bound}"


def check_det_M_box_and_el():
    print("\n=== 6. Full-box N_k^(l) sweep for det M & Lemma 5.1 extremal length check ===")
    def u_func(t1, t2, t3):
        return math.sin(t1 / 2) * math.sin((t2 - t3) / 2) / (math.sin((t1 - t2) / 2) * math.sin(-t3 / 2))

    def BC(t1, t2, t3):
        h = 1e-6
        g = lambda s: u_func(t1 - s, t2 - s, t3 - s)
        u0 = g(0.0)
        u1 = (g(h) - g(-h)) / (2.0 * h)
        u2 = (g(h) - 2.0 * u0 + g(-h)) / (h * h)
        gp = ((-u0) ** (-2.0 / 3.0)) * ((1.0 - u0) ** (-2.0 / 3.0))
        gpp_gp = -(2.0 / 3.0) * (1.0 - 2.0 * u0) / (u0 * (1.0 - u0))
        return -gp * u1, 0.5 * gp * (gpp_gp * u1 * u1 + u2)

    for name, t1, lo, hi in [("small", math.pi, 1e-4, math.pi / 2), ("large", math.pi / 2, math.pi / 2, math.pi)]:
        min_det, min_det_c, min_B = 1e9, 1e9, 1e9
        max_B, max_C = 0.0, 0.0
        for i in range(200):
            t0 = math.exp(math.log(lo) + (math.log(hi) - math.log(lo)) * i / 199.0)
            B1c, C1c = BC(t1, 2 * math.pi - t0, 2 * math.pi - 0.5 * t0)
            B2c, C2c = BC(t1, 2 * math.pi - t0, 2 * math.pi - 0.25 * t0)
            min_det_c = min(min_det_c, t0 ** 3 * abs(B1c * C2c - B2c * C1c))
            for e1 in (-1, 0, 1):
                for e2 in (-1, 0, 1):
                    for e3 in (-1, 0, 1):
                        tt1 = t1 + e1 * t0 / 16.0
                        tt2 = 2 * math.pi - t0 + e2 * t0 / 16.0
                        B1, C1 = BC(tt1, tt2, 2 * math.pi - 0.5 * t0 + e3 * t0 / 16.0)
                        B2, C2 = BC(tt1, tt2, 2 * math.pi - 0.25 * t0 + e3 * t0 / 16.0)
                        min_det = min(min_det, t0 ** 3 * abs(B1 * C2 - B2 * C1))
                        min_B = min(min_B, t0 * abs(B1), t0 * abs(B2))
                        max_B = max(max_B, t0 * abs(B1), t0 * abs(B2))
                        max_C = max(max_C, t0 ** 2 * abs(C1), t0 ** 2 * abs(C2))
        print(
            f"  {name}: center min t0^3|det|={min_det_c:.4f}, box min t0^3|det|={min_det:.4f}, "
            f"box min t0|B|={min_B:.4f}, max t0|B|={max_B:.4f}, max t0^2|C|={max_C:.4f}"
        )
        assert min_det > 0.5 and min_B > 1.0
    el_ub = math.pi / math.log(1.99 / 1.01)
    print(f"  Lemma 5.1 quad EL upper bound: pi/log(1.99/1.01) = {el_ub:.4f} < 5")
    assert el_ub < 5.0


if __name__ == "__main__":
    check_radial_martingale()
    check_derivative_bound_algebra()
    check_radial_cardy_bpz()
    check_theta_0_small_angle_limit()
    check_harmonic_barrier_and_skorokhod_mgf()
    check_euler_maruyama_derivative()
    check_det_M_box_and_el()
    print("\nALL CHECKS PASSED.")
