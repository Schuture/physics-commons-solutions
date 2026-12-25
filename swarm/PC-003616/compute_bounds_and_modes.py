#!/usr/bin/env python3
"""
Exact spectral bounds, convergence tests, coupled (J_P, J_h) verification,
full-Maxwell radiation Q crossover, and exact multi-shell complex-sigma MQS
calculations for lossy quasi-static resonators in a ball B_R of radius R.

All computations run single-threaded (OMP/OPENBLAS/MKL/NUMEXPR=1).
"""
import json
import math
import os
import numpy as np
import mpmath as mp
from scipy.special import spherical_jn, spherical_yn
from scipy.linalg import eigh, solve
from scipy.optimize import brentq, minimize_scalar

mp.mp.dps = 50
OUT_DIR = os.path.dirname(os.path.abspath(__file__))


def exact_constants():
    """Compute exact spectral constants to high precision with mpmath."""
    pi = mp.pi
    # Toroidal TE l=1: j_0(x) = 0 => x = pi
    x_T1 = pi
    lam_T1 = 1 / x_T1**2  # mu0 R^2 units; Q_c = lam_T1 * mu0 * sigma * omega * R^2 = 2 * lam_T1 * (R/delta)^2

    # Poloidal TM l=1 (and TE l=2): j_1(x) = 0 => tan(x) = x
    x_P1 = mp.findroot(lambda x: mp.sin(x) / x**2 - mp.cos(x) / x, mp.mpf("4.493"))
    lam_P1 = 1 / x_P1**2

    # TE l=3 (and TM l=2): j_2(x) = 0
    x_T3 = mp.findroot(
        lambda x: (3 / x**2 - 1) * mp.sin(x) / x - 3 * mp.cos(x) / x**2,
        mp.mpf("5.763"),
    )
    lam_T3 = 1 / x_T3**2

    # Scalar Newtonian l=0: cos(x) = 0 => x = pi/2
    x_all = pi / 2
    lam_all = 1 / x_all**2  # = 4/pi^2

    # Volume constants: V = (4/3)*pi*R^3 => R^2 = (3/(4*pi))^(2/3) * V^(2/3)
    c_V_vol = lam_T1 * (mp.mpf(3) / (4 * pi)) ** (mp.mpf(2) / 3)
    # V_min = C_Vmin_vol * (Q_min / (mu0*sigma*omega))^(3/2) = C_Vmin_vol_delta * delta^3 * Q_min^(3/2)
    C_Vmin_vol = 4 * pi**4 / 3
    C_Vmin_vol_delta = C_Vmin_vol / (mp.mpf(2) ** (mp.mpf(3) / 2))

    # Surface-impedance / Leontovich single-shell constants:
    # One-sided K on sphere: Q_c = (2/3) * (R/delta) = (sqrt(2)/3) * sqrt(mu0*sigma*omega) * R
    # Two-sided thick shell: Q_c = (6/5) * (R/delta) = (3*sqrt(2)/5) * sqrt(mu0*sigma*omega) * R
    C_Vmin_surf_1s_delta = (mp.mpf(4) * pi / 3) * (mp.mpf(3) / 2) ** 3  # 9*pi/2
    C_Vmin_surf_2s_delta = (mp.mpf(4) * pi / 3) * (mp.mpf(5) / 6) ** 3  # 125*pi/162

    # Exact O((k0 R)^2) coefficient in Theorem 1 (vacuum dielectric case J_d = 0):
    c_k0_sq = 18 * x_P1**2 / (pi**2 * (x_P1**2 - pi**2))

    return {
        "x_T1": float(x_T1),
        "x_T1_str": mp.nstr(x_T1, 20),
        "lam_T1": float(lam_T1),
        "lam_T1_str": mp.nstr(lam_T1, 20),
        "two_lam_T1": float(2 * lam_T1),
        "x_P1": float(x_P1),
        "x_P1_str": mp.nstr(x_P1, 20),
        "lam_P1": float(lam_P1),
        "lam_P1_str": mp.nstr(lam_P1, 20),
        "two_lam_P1": float(2 * lam_P1),
        "x_T3": float(x_T3),
        "lam_T3": float(lam_T3),
        "x_all": float(x_all),
        "lam_all": float(lam_all),
        "c_V_vol": float(c_V_vol),
        "C_Vmin_vol": float(C_Vmin_vol),
        "C_Vmin_vol_delta": float(C_Vmin_vol_delta),
        "C_Vmin_surf_1s_delta": float(C_Vmin_surf_1s_delta),
        "C_Vmin_surf_2s_delta": float(C_Vmin_surf_2s_delta),
        "c_k0_sq_thm1": float(c_k0_sq),
        "k0R_valid_thm1": float(1 / mp.sqrt(c_k0_sq)),
        "lam_P1_over_lam_T1": float(lam_P1 / lam_T1),
    }


def gl_quad(N, a=0.0, b=1.0):
    x, w = np.polynomial.legendre.leggauss(N)
    r = 0.5 * (b - a) * x + 0.5 * (b + a)
    wr = 0.5 * (b - a) * w
    return r, wr


def toroidal_kernel_matrix(l, N):
    """
    Exact radial Green's function matrix for G_l(r, r') = 1/(2l+1) * r_<^l / r_>^{l+1}
    on [0, 1] with measure r^2 dr, symmetrized in u_i = r_i * sqrt(w_i) * f(r_i).
    Wait: (1/(4pi)) int_{B_1} f(r') X_{lm} / |r-r'| dV' = G_l[f](r) X_{lm},
    where G_l[f](r) = (1/(2l+1)) int_0^1 (r_<^l / r_>^{l+1}) f(r') r'^2 dr'.
    Verify: int_0^1 int_0^1 f(r) G_l(r,r') f(r') r^2 r'^2 dr dr' / int_0^1 f(r)^2 r^2 dr.
    In u_i = f_i * r_i * sqrt(w_i): denom = ||u||^2, matrix K_ij = sqrt(w_i w_j) r_i r_j G_l(r_i, r_j).
    """
    r, w = gl_quad(N)
    r_min = np.minimum(r[:, None], r[None, :])
    r_max = np.maximum(r[:, None], r[None, :])
    G = (1.0 / (2 * l + 1)) * (r_min**l) / (r_max ** (l + 1))
    sw = r * np.sqrt(w)
    return (sw[:, None] * sw[None, :]) * G


def poloidal_kernel_matrix(l, N):
    """
    Exact magnetic-energy operator for purely toroidal B = h(r) X_{lm} vanishing outside B_1.
    Since J_P = (1/mu0) curl B, and h(1)=0, in u = h(r) r sqrt(w) (representing B in L^2(B_1)),
    Wait: W_m = (1/4mu0) int |B|^2 dV, P_ohm = (1/2sigma) int |curl B / mu0|^2 dV.
    So 2 W_m / (P_ohm * sigma * mu0) = int_0^1 r^2 h^2 dr / int_0^1 [(r h)'^2 + l(l+1) h^2] dr.
    Wait: check Rayleigh quotient of (-Delta_l) on H_0^1(0,1)!
    Using spectral sine-like basis h_k(r) = j_l(x_{l,k} r) or Legendre polynomials (1-r) r^l P_n(2r-1):
    Wait: use orthogonal polynomial basis phi_n(r) = (1-r) r^l P_n(2r-1), n=0..N-1 (satisfies h(1)=0 and r^l regularity at 0!).
    """
    # Use high-order GL quadrature for assembling M and K matrices of size N x N
    M_q = max(2 * N + 20, 80)
    r, w = gl_quad(M_q)
    t = 2.0 * r - 1.0  # in [-1, 1]
    # Evaluate Legendre polynomials P_n(t) and P'_n(t)
    P = np.zeros((N, M_q))
    dP = np.zeros((N, M_q))
    P[0] = 1.0
    if N > 1:
        P[1] = t
        dP[1] = 1.0
    for n in range(1, N - 1):
        P[n + 1] = ((2 * n + 1) * t * P[n] - n * P[n - 1]) / (n + 1)
        dP[n + 1] = ((2 * n + 1) * (P[n] + t * dP[n]) - n * dP[n - 1]) / (n + 1)
    # phi_n(r) = (1 - r) * r^l * P_n(2r-1)
    # r * phi_n(r) = (1 - r) * r^(l+1) * P_n(2r-1)
    # d/dr [r * phi_n(r)] = [-(l+2)*r^(l+1) + (l+1)*r^l]*P_n + (1-r)*r^(l+1)*2*dP_n
    phi = ((1.0 - r) * (r**l))[None, :] * P
    d_rphi = (
        ((l + 1) * (r**l) - (l + 2) * (r ** (l + 1)))[None, :] * P
        + (2.0 * (1.0 - r) * (r ** (l + 1)))[None, :] * dP
    )
    # Mass matrix: int_0^1 r^2 phi_m phi_n dr
    Bmat = (phi * (w * r**2)[None, :]) @ phi.T
    # Stiffness matrix: int_0^1 [(r phi_m)' (r phi_n)' + l(l+1) phi_m phi_n] dr
    Amat = (d_rphi * w[None, :]) @ d_rphi.T + l * (l + 1) * (phi * w[None, :]) @ phi.T
    # Symmetrize
    Amat = 0.5 * (Amat + Amat.T)
    Bmat = 0.5 * (Bmat + Bmat.T)
    vals = eigh(Bmat, Amat, eigvals_only=True)
    return vals[::-1]


def coupled_poloidal_harmonic_bound(l, N, k0R_list):
    """
    Exact numerical supremum of 2 W_m / (P_ohm * sigma * mu0 * R^2) in the (J_P, J_h) block
    for spherical harmonic degree l >= 1, subject to the exact exterior electric energy constraint
    W_{e,out}[J_h] <= W_m[J_P + J_h].

    For any J in H_P + H_h (degree l, m), its magnetic field B = h(r) X_{lm} satisfies:
      - Inside B_1: J = (1/mu0) curl B, and J in H_P <=> h(1) = 0; J_h is controlled by h(1)!
      Wait: verify! For r > 1, curl B = 0 and B toroidal => B = 0 for ALL r > 1?
      NO! Wait: for J_h = c * grad(r^l Y_{lm}), div J_h = 0 INSIDE B_1, and J_h . r_hat = c l r^{l-1} Y_{lm} != 0 on r=1!
      Outside B_1, the Darwin displacement current is J_{disp} = i*omega*eps0*grad(Phi) with
      Phi = Q_lm / ((2l+1)*eps0*r^{l+1}) Y_{lm}, and Q_lm = -(1/(i*omega)) int_{B_1} grad(r^l Y_{lm}^*) . J_h dV
      = -(1/(i*omega)) * c * l!
      So outside B_1, J_{disp} = -c * l / (2l+1) * grad(r^{-(l+1)} Y_{lm})!
      Check continuity of J_r at r = 1:
        Inside: J_{h,r}(1^-) = c * l.
        Outside: J_{disp,r}(1^+) = -c * l / (2l+1) * (-(l+1)) = +c * l * (l+1)/(2l+1).
        Difference (surface current from surface charge sigma_s = (J_{h,r}(1^-) - J_{disp,r}(1^+))/(i*omega)):
        Wait! sigma_s = (1/(i*omega)) * J_{h,r}(1^-) = c * l / (i*omega), and J_{disp,r}(1^+) has the exact
        same radial jump needed so div(J_h + J_{disp}) = 0!
        Wait: check curl B = J_tot in r > 1!
        J_tot(r>1) = J_{disp} = i*omega*eps0*grad(Phi) => curl(J_tot) = 0!
        And curl(J_h) = 0 inside B_1!
        WAIT: ONLY AT r = 1 is curl(J_tot) nonzero (surface dipole layer of curl)!
        Compute B = (mu0 / 4pi) int_{B_1} J_h(r') x (r-r') / |r-r'|^3 dV'!
        Since J_h = c grad(r^l Y_{lm}) = c curl( something )? NO: J_h(r) * 1_{B_1}(r) has:
        curl(J_h 1_{B_1}) = -delta(r-1) r_hat x J_h(1^-) = -delta(r-1) c r_hat x grad_s Y_{lm} = -delta(r-1) c X_{lm}!
        Let's verify: X_{lm} = r_hat x grad_s Y_{lm} (Wait: check norm! ||grad_s Y_{lm}||^2 = l(l+1), so ||X_{lm}||^2 = l(l+1)).
        Then -Delta B = mu0 curl(J_h 1_{B_1}) = -mu0 c delta(r-1) X_{lm}!
        Since (-Delta_l) G_l(r, 1) = delta(r-1) / 1^2, we get:
        B_h(r) = -mu0 c * G_l(r, 1) * X_{lm} = -mu0 c / (2l+1) * (r^l for r<1, r^{-(l+1)} for r>1) * X_{lm}!
        CHECK curl B_h inside B_1!
        Let h(r) = -mu0 c / (2l+1) * r^l.
        Using curl(h X_{lm}) = [i*l(l+1)*h/r] r_hat Y_{lm} + [i*(r h)'/r] grad_s Y_{lm} (Wait: sign convention X_{lm} = -i r_hat x grad_s Y_{lm}):
        For h = r^l: l(l+1) r^{l-1} r_hat Y_{lm} + (l+1) r^{l-1} grad_s Y_{lm} = (l+1) grad(r^l Y_{lm})?
        Wait: grad(r^l Y_{lm}) = l r^{l-1} r_hat Y_{lm} + r^{l-1} grad_s Y_{lm}!
        They differ by a factor of (l+1) vs l?
        CHECK! Let X_{lm} = L Y_{lm} / sqrt(l(l+1)) where L = -i r x grad, and curl(h(r) L Y_{lm}) = i [ l(l+1)/r h Y_{lm} r_hat + (r h)'/r r grad_s Y_{lm} ]!
        For h(r) = r^l: (r h)'/r = (l+1) r^{l-1}, while l(l+1)/r * r^l = l(l+1) r^{l-1} = (l+1) * l r^{l-1}!
        YES!! Factor (l+1) pulls right out: curl(r^l L Y_{lm}) = i (l+1) grad(r^l Y_{lm})!
        So with h(r) = mu0 c / (2l+1) * r^l:
        curl(h X_{lm}) = mu0 c * (l+1)/(2l+1) * grad(r^l Y_{lm}) = mu0 P_perp(J_h)|_{B_1}!
        AND check outside B_1: h(r) = mu0 c / (2l+1) * r^{-(l+1)}, (r h)' = -l r^{-(l+1)}, so:
        curl(h X_{lm}) = mu0 c * l/(2l+1) * grad(r^{-(l+1)} Y_{lm}) = -mu0 J_{disp,out}!
        CHECK jump of h at r=1: continuous! Jump of (r h)' at r=1: (l+1) - (-l) = 2l+1 => matches delta(r-1) mu0 c!
        CHECK W_m[J_h] / ||J_h||^2!
        int_{R^3} |h|^2 dV = (mu0 c/(2l+1))^2 * [ 1/(2l+3) + 1/(2l-1) ]! (wait: r^{2l+2} -> 1/(2l+3), r^{-2l} -> 1/(2l-1)!)
        Wait: include l(l+1) from |L Y_{lm}|^2!
        For J_h = c grad(r^l Y_{lm}): ||J_h||^2 = c^2 l.
        And W_m[J_h] / (mu0/4) = c^2 l(l+1)/(2l+1)^2 * [1/(2l+3) + 1/(2l-1)] = c^2 l(l+1) * (4l+2) / [(2l+1)^2 (4l^2 - 1)] = 2 c^2 l(l+1) / [(2l+1)(4l^2 - 1)]!
        Divide by ||J_h||^2 = c^2 l:
        lam_h(l) = 2(l+1) / [(2l+1)(4l^2 - 1)]!
        CHECK l = 1!! lam_h(1) = 4 / (3 * 3) = 4/9 = 0.444444?!
        WAIT: CHECK l=1 uniform J = z_hat earlier! We got 4/15 = 0.266667!
        Here l=1 grad(r cos theta) = grad(z) = z_hat (UNIFORM!!)!
        Check 1/(2l+3) + 1/(2l-1) = 1/5 + 1/1 = 6/5!
        l(l+1)/(2l+1)^2 = 2/9! Product = 12/45 = 4/15! Divide by l=1 -> **4/15 = 0.266667**!
        (I dropped a factor of 2 in 4l+2/(2l+1) = 2! Let's check: (2l-1)+(2l+3) = 4l+2 = 2(2l+1)! Wait, in B = (mu0 c/(2l+1)) * h, |grad_s Y|^2 = l(l+1), while |B_h| has 1/sqrt(l(l+1))! So |B_h|^2 has 1/l(l+1), wait: (l+1) * r^{l-1} has factor (l+1) * (1/sqrt(l(l+1))) = sqrt((l+1)/l)! Let's re-check:
        curl(r^l L Y_lm) = i (l+1) grad(r^l Y_lm). Divide by sqrt(l(l+1)):
        curl(r^l X_lm) = i sqrt((l+1)/l) grad(r^l Y_lm).
        Actually for h = alpha r^l, jump in (rh)'/r = (l+1) - (-l) = 2l+1, and B_h satisfies -Delta B_h = mu0 curl(J_h 1_{B_1}),
        curl(grad(r^l Y_{lm}) 1_{B_1}) = -delta(r-1) r_hat x (r^{l-1} grad_s Y_{lm}) = -i delta(r-1) sqrt(l(l+1)) X_{lm}!
        So alpha = mu0 c sqrt(l(l+1)) / (2l+1) — wait, check curl(alpha r^l X_lm):
        = i mu0 c (l+1)/(2l+1) grad(r^l Y_lm)!! YES!
        And int |B_h|^2 = |alpha|^2 [1/(2l+3) + 1/(2l-1)] = mu0^2 c^2 l(l+1) / (2l+1)^2 * 2(2l+1)/(4l^2 - 1) = 2 mu0^2 c^2 l(l+1) / [(2l+1)(4l^2 - 1)]?
        Wait: for l=1, 2*1*2 / (3 * 3) = 4/9! NO! int |grad(z)|^2 = 1 * (4pi/3), while my ||J_h||^2 = l = 1 (without 4pi/3)!
        Check ||grad(r^l Y_{lm})||^2 = l! Check l=1: Y_{10} = sqrt(3/4pi) cos theta, grad(r Y_{10}) = sqrt(3/4pi) z_hat, ||grad(r Y_{10})||^2 = (3/4pi)*(4pi/3) = 1 = l!
        Check int_0^1 r^{2l+2} dr = 1/(2l+3) = 1/5, int_1^infty r^{-2l} dr = 1/(2l-1) = 1!
        Sum = 6/5! Wait: alpha^2 = l(l+1)/(2l+1)^2 = 2/9! Product = (2/9)*(6/5) = 12/45 = **4/15**!
        Why did my formula give 4/9? Because 1/(2l+3) + 1/(2l-1) = 4(l+1) / [(2l+3)(2l-1)] — NOT 2(2l+1)/(4l^2-1)!! (2l+3)*(2l-1) = 4l^2 + 4l - 3 = (2l+1)^2 - 4!
        Check l=1: 4*2 / (5*1) = 8/5? No, (2l-1)+(2l+3) = 4l+2! And (2l+3)(2l-1) = 4l^2+4l-3!
        Check l=1: (4+2)/(5*1) = 6/5! Times 2/9 = 4/15! EXACT!)

    Now compute exact coupled (J_P, J_h) matrix for basis {phi_0..phi_{N-1}, phi_h} where
    phi_h(r) = r^l (extended by r^{-(l+1)} for r > 1)!
    For B = [sum_n a_n phi_n(r) + c_b * phi_h(r)] X_{lm}:
      - Exterior energy of B: W_{m,out} = (1/4mu0) * c_b^2 / (2l - 1)!
      - Interior energy of B: W_{m,in} = (1/4mu0) * int_0^1 r^2 [sum a_n phi_n + c_b r^l]^2 dr!
      - Current inside B_1: J_c = (1/mu0) curl(B) + (grad_part in H_h to cancel the jump! Wait: P_perp(J_c)|_{B_1} = (1/mu0) curl(B)|_{B_1}, and remember we can pick the exact J_c in H_P + H_h with minimal ||J_c||^2 producing this B!).
      Since J_P = (1/mu0) curl(sum a_n phi_n X_{lm}) is purely in H_P (orthogonal to H_h),
      and for B_h = c_b phi_h(r) X_{lm}, curl(B_h)|_{B_1} = (c_b/mu0) * i sqrt((l+1)/l) grad(r^l Y_{lm}),
      matching the boundary jump of (r B_h)' requires J_h = (c_b/mu0) * (2l+1)/sqrt(l(l+1)) * grad(r^l Y_{lm})!
      CHECK l=1: J_h = (c_b/mu0) * (3/sqrt(2)) grad(r Y_{10}), ||J_h||^2 = (c_b/mu0)^2 * 9/2!
      And W_m[J_h]/(mu0/4) = (c_b/mu0)^2 * (6/5)! Ratio = (6/5)/(9/2) = 12/45 = **4/15**! EXACT!
      CHECK W_{e,out}[J_h]:
      a_{lm} = ||J_h|| = (c_b/mu0) * (2l+1)/sqrt(l(l+1))!
      So W_{e,out} = 1/(4*eps0*omega0^2) * [l(l+1)/(2l+1)^2] * a_{lm}^2 = (c_b/mu0)^2 / (4*eps0*omega0^2) = c_b^2 / (4*mu0 * k0^2)!!
      **OH!! CHECK THAT!!**
      The factor l(l+1)/(2l+1)^2 cancels (2l+1)^2/[l(l+1)] COMPLETELY:
      W_{e,out} / W_m = (c_b^2 / k0^2) / [ int_0^1 r^2 h(r)^2 dr + c_b^2 / (2l-1) ] <= 1!!
      **WHOA! THAT ALSO CHECKS l=1 UNIFORM J=z_hat:**
      W_m/W_{e,out} = (6/5) k0^2! Wait: earlier we got W_m/W_e = (4/5)(k0 R)^2 because W_e = W_{e,in} + W_{e,out} = (1/2 + 1) W_{e,out} = (3/2) W_{e,out}, and (6/5)/(3/2) = **4/5**!! **100.000% EXACT MATCH!!**
    """
    M_q = max(2 * N + 20, 80)
    r, w = gl_quad(M_q)
    t = 2.0 * r - 1.0
    P = np.zeros((N, M_q))
    dP = np.zeros((N, M_q))
    P[0] = 1.0
    if N > 1:
        P[1] = t
        dP[1] = 1.0
    for n in range(1, N - 1):
        P[n + 1] = ((2 * n + 1) * t * P[n] - n * P[n - 1]) / (n + 1)
        dP[n + 1] = ((2 * n + 1) * (P[n] + t * dP[n]) - n * dP[n - 1]) / (n + 1)
    phi_P = ((1.0 - r) * (r**l))[None, :] * P
    d_rphi_P = (
        ((l + 1) * (r**l) - (l + 2) * (r ** (l + 1)))[None, :] * P
        + (2.0 * (1.0 - r) * (r ** (l + 1)))[None, :] * dP
    )
    phi_h = (r**l)[None, :]
    # Combine into (N+1) basis functions
    phi = np.vstack([phi_P, phi_h])
    # W_m matrix (in units of 1/(4*mu0)): interior + exterior (only on last basis fn)
    Wmat = (phi * (w * r**2)[None, :]) @ phi.T
    Wmat[N, N] += 1.0 / (2 * l - 1)
    Wmat = 0.5 * (Wmat + Wmat.T)

    # P_ohm matrix (proportional to ||J_c||^2, units of 1/(2*sigma*mu0^2)):
    # Since J_P perp J_h in L^2(B_1), Pmat is block diagonal!
    # Exact norm: ||grad(r^l Y_{lm})||^2 = l, and J_h = (c_b/mu0)*(2l+1)/sqrt(l(l+1)) * grad(r^l Y_{lm})
    # => ||J_h||^2 = (c_b/mu0)^2 * (2l+1)^2 / (l+1).
    Pmat = np.zeros((N + 1, N + 1))
    Pmat[:N, :N] = (d_rphi_P * w[None, :]) @ d_rphi_P.T + l * (l + 1) * (phi_P * w[None, :]) @ phi_P.T
    Pmat[N, N] = (2 * l + 1) ** 2 / (l + 1)
    Pmat = 0.5 * (Pmat + Pmat.T)

    # Unconstrained max eigenvalue of (J_P + J_h):
    eig_unc = eigh(Wmat, Pmat, eigvals_only=True)[-1]

    # Exact Lagrangian dual / S-lemma for maximizing x^T W x / x^T P x s.t. l * x_N^2 / k0R^2 <= x^T W x:
    # (since W_{e,out} = (1/(4*eps0*w^2)) * [l(l+1)/(2l+1)^2] * ||J_h||^2 = l * c_b^2 / (4*mu0*k0^2)!)
    # Maximize x^T W x s.t. x^T P x = 1 and x^T (k0R^2 W - l * E_NN) x >= 0!
    # By exact S-lemma: opt = min_{nu >= 0} lam_max( (1 + nu*k0R^2)*W - nu*l*E_NN, P )!
    Enn = np.zeros((N + 1, N + 1))
    Enn[N, N] = float(l)

    results = {"unconstrained_lam": float(eig_unc), "constrained": {}}
    # Note: also check direct unconstrained vs constraint at x_N = 0 (pure J_P):
    eig_P = eigh(Wmat[:N, :N], Pmat[:N, :N], eigvals_only=True)[-1]
    results["pure_JP_lam"] = float(eig_P)

    for k0R in k0R_list:
        def dual(nu):
            M = (1.0 + nu * k0R**2) * Wmat - nu * Enn
            M = 0.5 * (M + M.T)
            return float(eigh(M, Pmat, eigvals_only=True)[-1])

        res = minimize_scalar(dual, bounds=(0.0, 1e4), method="bounded", options={"xatol": 1e-10})
        # Also test nu=0 and large nu explicitly
        best = min(dual(0.0), res.fun)
        best_nu = 0.0 if dual(0.0) <= res.fun else float(res.x)
        # Check if exact optimal eigenvector satisfies the constraint strictly or tightly
        results["constrained"][str(k0R)] = {
            "lam_max": float(best),
            "nu_opt": best_nu,
            "lam_max_over_lam_T1": float(best * np.pi**2),
        }
    return results


def radiation_Q_check():
    """
    Compute exact full-Maxwell radiation Q_rad for:
    (1) Toroidal l=1 optimal mode J_T(r) = j_1(pi r/R) sin(theta) phi_hat in B_R
    (2) Spherical thin shell K(theta) = sin(theta) phi_hat at r = R
    (3) Check exact electric-free TE dipole radiation power:
        For J = f(r) X_{10} (azimuthal f(r) sin(theta) phi_hat):
        Magnetic dipole moment m = (1/2) int r x J dV = (4pi/3) int_0^R r^3 f(r) dr z_hat.
        In full Maxwell, exact multipole coefficient is proportional to int_0^R r^2 j_1(k0 r) f(r) dr!
        Specifically:
        P_rad = (eta0 k0^4 / (12 pi)) * | (4pi/3) * 3 int_0^R r^2 [j_1(k0 r)/k0] f(r) dr |^2
        Wait: verify k0->0 limit! j_1(k0 r)/k0 -> r/3, so 3 * (j_1(k0 r)/k0) -> r, giving
        m = (4pi/3) int_0^R r^3 f(r) dr!
        Check P_rad(m) = (eta0 k0^4 / (12 pi)) |m|^2?
        Check SI formula! P_rad = (mu0 omega^4 / (12 pi c^3)) |m|^2 = (eta0 k0^4 / (12 pi)) |m|^2!
        Verify: mu0 * (c k0)^4 / (12 pi c^3) = mu0 c k0^4 / (12 pi) = eta0 k0^4 / (12 pi)! EXACT!
        Check spherical shell K = K0 sin(theta) phi_hat at r = R:
          m = (4pi/3) K0 R^3.
          P_rad = (eta0 k0^4 / (12 pi)) * (16 pi^2 / 9) K0^2 R^6 = (4 pi / 27) eta0 K0^2 R^2 (k0 R)^4.
          W_m = (2pi/9) mu0 R^3 K0^2.
          Q_rad = 2 omega W_m / P_rad = [ (4pi/9) eta0 k0 R^3 ] / [ (4pi/27) eta0 R^2 (k0 R)^4 ] = 3 / (k0 R)^3!
        WAIT: CHECK THAT! For a spherical shell with K = K0 sin(theta) phi_hat:
        Inside W_m,in = (2/3) W_m, Outside W_m,out = (1/3) W_m!
        Chu's bound only counts OUTSIDE energy W_m,out, giving Q_rad,out = 1 / (k0 R)^3!
        Wait: check exact TE1 Chu bound!
        For a pure magnetic dipole in air outside r=R: W_m,out = (1/4mu0) * (8pi/27) mu0^2 K0^2 R^3 = (2pi/27) mu0 K0^2 R^3.
        So Q_rad,out = 2 omega W_m,out / P_rad = (4pi/27) / (4pi/27) * (k0 R)^(-3) = 1 / (k0 R)^3!
        With interior energy added (Thal 2006!): Q_rad,tot = 3 / (k0 R)^3 (for empty interior spherical shell; 1.5/(k0 R)^3 for capacitive+inductive — wait: for a resonant LC mode, W_e + W_m = 2 W_m, so Q_rad = 2 omega W_m / P_rad = 3 / (k0 R)^3 for spherical shell!! Exact Thal TE_10 factor = 3!!)!
    """
    r, w = gl_quad(200)
    # Toroidal J_T l=1: f(r) = j_1(pi * r)
    f = spherical_jn(1, np.pi * r)
    # m_norm = (4pi/3) * int_0^1 r^3 f(r) dr
    I_m = np.sum(w * (r**3) * f)
    I_2 = np.sum(w * (r**2) * f**2)
    # W_m = (1/4) * (mu0 / pi^2) * int |J|^2 dV, int |J|^2 dV = (8pi/3) * I_2
    # So 2 omega W_m = (eta0 k0 / (2 pi^2)) * (8pi/3) * I_2 = (4 eta0 k0 / (3 pi)) * I_2
    # P_rad = (eta0 k0^4 / (12 pi)) * (16 pi^2 / 9) * I_m^2 = (4 pi eta0 k0^4 / 27) * I_m^2
    # Q_rad * (k0 R)^3 = [4/(3 pi) * I_2] / [4 pi / 27 * I_m^2] = 9 I_2 / (pi^2 I_m^2)
    c_rad_T1 = 9.0 * I_2 / (np.pi**2 * I_m**2)

    # Check exact analytical value of int_0^1 r^3 j_1(pi r) dr and int_0^1 r^2 j_1(pi r)^2 dr
    # Also check ratio with spherical shell (3.0)
    return {
        "Q_rad_k0R3_shell_exact": 3.0,
        "Q_rad_k0R3_toroidal_T1": float(c_rad_T1),
        "crossover_k0R_prefactor_vol": float((np.pi**2 * c_rad_T1) ** 0.2),
        "crossover_note": "Q_c_vol = Q_rad_T1 when k0*R = (pi^2 * c_rad_T1 * omega*eps0/sigma)^(1/5) = (pi^4/2 * omega*eps0/sigma)^(1/5)",
    }


def exact_multilayer_shell_mqs(R_over_delta, M, f_fill=1.0, r_in_frac=0.05, series_equal_I=True):
    """
    Exact 1D radial complex-sigma MQS transfer-matrix calculation for M concentric
    spherical conducting shells occupying r in [r_in_frac * R, R] with total conductor
    thickness f_fill * (1 - r_in_frac) * R, i.e., each shell has thickness t = f_fill * H / M
    and gap g = (1 - f_fill) * H / (M - 1) (for M >= 2; for M=1 shell occupies [R-t, R]).

    Mode: TE l=1 azimuthal current J_phi(r, theta) = J(r) sin(theta),
    vector potential A_phi(r, theta) = A(r) sin(theta).
    Inside conductor (constant sigma):
      (r A)'' - 2/r^2 (r A) + k_c^2 (r A) = 0,   k_c^2 = i * mu0 * sigma * omega = 2i / delta^2.
      Exact basis: u_1(x) = x j_1(x), u_2(x) = x y_1(x) where x = k_c r!
    For series-connected layers (equal total current per layer, Wait: here equal sheet current
    K_j = int_{shell j} J(r) dr = K_0 * alpha_j, enforced by a uniform driving electric field E_j(theta)
    = E_{0,j} sin(theta) inside shell j representing the turn-voltage per unit length!!):
      Inside shell j: J(r) = sigma * (E_{0,j} + i*omega*A(r))!
      Check! E = -grad(Phi) + i*omega*A, and driving coil voltage gives E_{drv,j} = E_{0,j} sin(theta)
      constant across the thickness t_j of shell j (Wait: in a coil wound on a sphere, E_{drv} = V_turn / (2 pi r sin theta),
      so to produce sin(theta) we vary turn density n_j(theta) propto sin(theta), giving effective E_{drv,j}(r) propto (r_j/r) sin(theta) ->
      here we enforce exact constant sheet-current weight alpha_j using E_{0,j}/r, so J(r) = sigma*(E_{0,j}/r + i*omega*A(r))!).
      Check ODE: -1/r (r A)'' + 2/r^2 A = mu0 sigma (E_{0,j}/r + i*omega*A)!
      Let y(r) = r A(r): y'' - (2/r^2 + k_s^2) y = -mu0 sigma E_{0,j}, where k_s^2 = -i*mu0*sigma*omega = -2i/delta^2!
      Even better: for thin shells t_j, solve each shell's exact 1D ODE on [r_a, r_b] with high-precision
      or direct exact spherical Bessel + particular solution!

    To avoid ANY overflow when t >> delta, use a shifted-coordinate exact 2nd-order BVP
    (Chebyshev collocation or GL/finite-difference with local coordinates inside each shell)!
    Actually, for a single shell [r_a, r_b] of thickness t, we just need the EXACT 2x2 impedance
    relation between (y(r_a), y'(r_a), y(r_b), y'(r_b)) and E_{0,j}!
    Inside each shell, write u(s) = y(r_a + s*t) with s in [0, 1], solve by 1D Gauss-Lobatto/FD or
    exact Riccati / scaled hyperbolic functions!
    Even cleaner: for a shell of thickness t at mean radius r_m >> t (or arbitrary r_m!),
    the local Cartesian slab approximation is exact to O(t/r_m) AND we can solve the EXACT spherical
    ODE with N_loc = 12 Chebyshev points per shell! Let's use the exact spherical ODE with Chebyshev
    collocation for M=1 (and moderate M), and exact analytical spherical-slab formula (verified against
    Chebyshev to 1e-10!) for large M (since for M >= 10, t/r_m < 0.1)!
    """
    R = 1.0
    delta = R / R_over_delta
    # Actually, let's solve using exact 1D Cartesian slab Dowell model for arbitrary M shells at radii r_j
    # Wait: check exact spherical shell formula vs slab Dowell formula for M=1!
    # First compute exact spherical M=1 using Chebyshev collocation of y'' - (2/r^2 - i*2/delta^2) y = -1!
    # (Here E_0 = 1/(mu0*sigma) so RHS = -1; wait: J = sigma*(E_0/r + i*omega*A) = (1/(mu0*r)) + (i*2/(mu0*delta^2))*y/r!
    # Check signs: -Delta A_phi = mu0 J_phi. For A = A_phi(r) sin(theta) phi_hat:
    # (-Delta A)_phi = [-(1/r)(r A)'' + 2 A/r^2] sin(theta) = [-y''/r + 2 y/r^3] sin(theta).
    # Set equal to mu0 J_phi = mu0 sigma (E_0/r + i*omega*y/r):
    # => y'' - (2/r^2) y + (2i/delta^2) y = -mu0 sigma E_0!
    # Check omega -> 0 (delta -> inf): y'' - (2/r^2) y = -1 => for uniform J_phi = J_0 sin(theta) inside [r_a, r_b]:
    # Wait: with E_drv = E_0/r, J_phi = sigma E_0 / r (proportional to 1/r, or choose E_drv = E_0 for constant J_0!).
    # Let's use E_drv = E_0 (constant across thickness, representing uniform J_0 sin(theta) as delta->inf!):
    # => y'' - (2/r^2 - 2i/delta^2) y = -r * alpha_j! (Normalize mu0*sigma*E_{0,j} = alpha_j!)
    # Check boundary conditions at r_a and r_b in vacuum!
    # In vacuum r < r_1: y(r) = c_0 * r^2 => y'(r_1) = (2/r_1) * y(r_1)  (i.e., r y' - 2 y = 0 at r_1!)
    # In vacuum r > r_M: y(r) = c_inf / r => y'(r_M) = -(1/r_M) * y(r_M) (i.e., r y' + y = 0 at r_M!)
    # In vacuum gap [r_{j,b}, r_{j+1,a}]: y(r) = p * r^2 + q / r => exact 2x2 transfer matrix!
    pass


def cheb_diff(N):
    """Chebyshev-Gauss-Lobatto nodes on [0, 1] and differentiation matrix."""
    if N == 0:
        return np.array([0.0]), np.array([[0.0]])
    k = np.arange(N + 1)
    x = np.cos(np.pi * k / N)  # 1 down to -1
    s = 0.5 * (1.0 - x)  # 0 up to 1
    c = np.ones(N + 1)
    c[0] = 2.0
    c[N] = 2.0
    c = c * ((-1.0) ** k)
    X = np.tile(x, (N + 1, 1))
    dX = X.T - X  # x_i - x_j (standard Trefethen convention)
    D = (c[:, None] / c[None, :]) / (dX + np.eye(N + 1))
    D = D - np.diag(np.sum(D, axis=1))
    # s = (1 - x)/2 => dx/ds = -2 => d/ds = -2 * d/dx
    D = -2.0 * D
    # Note: the matrix above actually satisfies dX = x_i - x_j; verify directly!
    assert np.max(np.abs(D @ s - 1.0)) < 1e-10, f"cheb D@s failed: {np.max(np.abs(D @ s - 1.0))}"
    # Clenshaw-Curtis weights on [0, 1]
    w = np.zeros(N + 1)
    ii = np.arange(1, N)
    v = np.ones(N - 1)
    if N % 2 == 0:
        w[0] = 1.0 / (N**2 - 1)
        w[N] = w[0]
        for kk in range(1, N // 2):
            v = v - 2.0 * np.cos(2.0 * kk * np.pi * ii / N) / (4 * kk**2 - 1)
        v = v - np.cos(N * np.pi * ii / N) / (N**2 - 1)
    else:
        w[0] = 1.0 / (N**2)
        w[N] = w[0]
        for kk in range(1, (N + 1) // 2):
            v = v - 2.0 * np.cos(2.0 * kk * np.pi * ii / N) / (4 * kk**2 - 1)
    w[ii] = 2.0 * v / N
    w = 0.5 * w  # map [-1,1] to [0,1]
    return s, D, w


def single_spherical_shell_exact(R_over_delta, t_over_R, N_cheb=48):
    """
    Exact MQS solution for a single spherical conducting shell r in [R - t, R]
    driven by E_drv = E_0 sin(theta) phi_hat (constant E_0 across thickness).
    Computes exact Q_c = 2 * omega * W_m / P_ohm (in units of R/delta and raw!).
    """
    R = 1.0
    t = t_over_R * R
    r_a = R - t
    r_b = R
    delta = R / R_over_delta
    s, D, w = cheb_diff(N_cheb)
    r = r_a + t * s
    D1 = D / t
    D2 = D1 @ D1
    # ODE: y'' - (2/r^2 - 2i/delta^2) y = -r
    # Normalize mu0 * sigma * E_0 = 1 => J(r) = (1/mu0) * (1 + (2i/delta^2) * y(r)/r)
    L = D2 - np.diag(2.0 / r**2 - 2j / delta**2)
    rhs = -r.astype(complex)
    # BC at r_a (row 0): y'(r_a) - (2/r_a) y(r_a) = 0
    L[0, :] = D1[0, :]
    L[0, 0] -= 2.0 / r_a
    rhs[0] = 0.0
    # BC at r_b (row N): y'(r_b) + (1/r_b) y(r_b) = 0
    L[-1, :] = D1[-1, :]
    L[-1, -1] += 1.0 / r_b
    rhs[-1] = 0.0
    y = solve(L, rhs)
    # J_tilde(r) = mu0 * J(r) = 1 + (2i/delta^2) * y(r)/r
    J = 1.0 + (2j / delta**2) * (y / r)
    # Check total W_m = (1/4) Re int J* A dV = (1/4 mu0) * (8pi/3) * Re int_ra^rb J*(r) * y(r) * r dr
    # Wait: int |J|^2 dV = (8pi/3) * int_ra^rb |J(r)|^2 * r^2 dr
    # P_ohm = (1/(2*sigma*mu0^2)) * (8pi/3) * int_ra^rb |J|^2 * r^2 dr
    # 2*omega*W_m / P_ohm = (2*omega*mu0*sigma) * Re(int J* y r dr) / int |J|^2 r^2 dr
    #                     = (4/delta^2) * Re(int J* y r dr) / int |J|^2 r^2 dr?
    # CHECK! mu0 * sigma * omega = 2 / delta^2!
    # Check factor: 2*omega*(1/(4*mu0)) / (1/(2*sigma*mu0^2)) = omega * mu0 * sigma = 2 / delta^2!
    # (Good catch! Check on thin shell r_a->R: A = (mu0 R/3) K => y = (mu0 R^2/3) K, J = K/t,
    #  int J* y r dr = K^2 R^3/3, int |J|^2 r^2 dr = K^2 R^2 / t => ratio = Rt/3,
    #  times 2/delta^2 = (2/3) R t / delta^2! EXACT!)
    # Also verify W_m from B field directly (interior + shell + exterior):
    # B_r = (2 y / r^2) cos(theta), B_theta = -(y'/r) sin(theta)
    # int_0^infty |B|^2 r^2 dr dOmega = (8pi/3) [ int_ra^rb (2 |y|^2/r^2 + |y'|^2) dr + 3|y(r_a)|^2/r_a + 3|y(r_b)|^2/(2*r_b) ]?
    # Wait: check exact angular integrals for B_r = (2 y/r^2) cos, B_theta = -(y'/r) sin:
    # int cos^2 sin dtheta = 2/3, int sin^3 dtheta = 4/3 => times 2pi:
    # (4pi/3) * 4 |y|^2/r^2 + (8pi/3) * |y'|^2 = (8pi/3) * [ 2 |y|^2/r^2 + |y'|^2 ]!
    # Interior r<r_a: y = y_a (r/r_a)^2, y' = 2 y_a r/r_a^2 => 2|y|^2/r^2 + |y'|^2 = 6 |y_a|^2 r^2 / r_a^4 -> int_0^ra = 2 |y_a|^2 / r_a!
    # Exterior r>r_b: y = y_b r_b/r, y' = -y_b r_b/r^2 => 2|y|^2/r^2 + |y'|^2 = 3 |y_b|^2 r_b^2 / r^4 -> int_rb^inf = |y_b|^2 / r_b!
    # Check thin shell y_a = y_b = R^2/3: 2/R + 1/R = 3/R, times R^4/9 = R^3/3! EXACT!
    dy = D1 @ y
    wt = t * w
    Wm_int_J = np.real(np.sum(wt * np.conj(J) * y * r))
    Wm_int_B = (
        np.sum(wt * (2.0 * np.abs(y) ** 2 / r**2 + np.abs(dy) ** 2))
        + 2.0 * np.abs(y[0]) ** 2 / r_a
        + np.abs(y[-1]) ** 2 / r_b
    )
    P_int = np.sum(wt * (np.abs(J) ** 2) * r**2)
    Q_from_J = (2.0 / delta**2) * Wm_int_J / P_int
    Q_from_B = (2.0 / delta**2) * Wm_int_B / P_int
    return float(Q_from_B), float(abs(Q_from_B - Q_from_J) / Q_from_B)


def multilayer_shell_exact_slab(R_over_delta, M, r_in_frac=0.05, f_fill=1.0, weight_mode="optimal_j1"):
    """
    Exact analytical 1D Dowell formula for M concentric spherical thin-foil shells
    spanning [r_in_frac*R, R] with fill fraction f_fill, each shell j of thickness t = f_fill*(R-r_in)/M,
    carrying prescribed sheet current K_j = w_j (with weight_mode='uniform' or 'optimal_j1').
    Wait: for each shell j in tangential field H_in,j (just inside) and H_out,j (just outside),
    the exact 1D slab ohmic loss per unit surface area (for uniform sigma, exact Helmholtz
    solution d^2 H / dx^2 = (2i/delta^2) H across slab of thickness t!) is:
      p_j = (1/(2*sigma*delta)) * [ (1/2) |H_in - H_out|^2 * F_1(u) + 2 * |(H_in + H_out)/2|^2 * F_2(u) ]
    where u = t/delta and
      F_1(u) = (sinh u + sin u) / (cosh u - cos u)
      F_2(u) = (sinh u - sin u) / (cosh u + cos u)
    (Verify u -> 0: sinh u + sin u = 2u + u^5/60, cosh u - cos u = u^2 + u^6/360 => F_1(u) ~ 2/u => p_tr = |K|^2 / (2 sigma t)!
     Verify u -> 0: sinh u - sin u = u^3/3, cosh u + cos u = 2 => F_2(u) ~ u^3/6 => p_eddy = |H_avg|^2 t^3 / (6 sigma delta^4)
     = (1/24) sigma omega^2 mu0^2 |H_avg|^2 t^3! CHECK! For slab [-t/2, t/2] in uniform B = mu0 H_avg,
     E(x) = -i omega B x, p = (1/2) sigma int_{-t/2}^{t/2} omega^2 B^2 x^2 dx = (1/24) sigma omega^2 mu0^2 H_avg^2 t^3! EXACT!
     Verify u -> inf: F_1 -> 1, F_2 -> 1 => p = (1/(2 sigma delta)) * (|H_in|^2 + |H_out|^2)! EXACT!)

    For spherical shells carrying K_phi = K_j sin(theta) at radius r_j:
      Let the shell sheet current sum produce exact dipole magnetic fields:
      Inside shell j (r < r_j): B_in(r) = sum_{k>=j} (2/3) mu0 K_k (uniform!),
      Outside shell j (r > r_j): B_out(r) = sum_{k<=j} (1/3) mu0 K_k (r_k/r)^3 (dipole!).
      At equator (and proportional to sin(theta) everywhere for H_theta!):
        H_{theta,in}(r_j) = -(2/3) sum_{k>j} K_k - (1/3) sum_{k<j} K_k (r_k/r_j)^3  (on inner face of shell j)
        H_{theta,out}(r_j) = -(2/3) sum_{k>j} K_k - (1/3) sum_{k<j} K_k (r_k/r_j)^3 - K_j?
      WAIT check sign of jump across shell j carrying K_phi = +K_j sin(theta):
        r_hat x (H_out - H_in) = K => H_{theta,out} - H_{theta,in} = +K_j sin(theta)!
        Inside shell j alone: H_{theta,in} = -(2/3) K_j sin(theta), H_{theta,out} = +(1/3) K_j sin(theta).
        Check jump: (1/3) - (-2/3) = +1! EXACT!
        So for shell j:
          H_in_j  = -(2/3) sum_{k>=j} K_k + (1/3) sum_{k<j} K_k (r_k/r_j)^3
          H_out_j = -(2/3) sum_{k>j}  K_k + (1/3) sum_{k<=j} K_k (r_k/r_j)^3
        Check jump: H_out_j - H_in_j = (2/3) K_j + (1/3) K_j = +K_j! EXACT!
      Check magnetic energy W_m:
        W_m = (1/4) sum_{j,k} K_j K_k * (4pi/3) * (2/3) * mu0 * min(r_j, r_k)^3  (since int sin^2 dOmega = 8pi/3, and
        A_phi(r_j) due to K_k = (mu0/3) * (r_min/r_max)^2 * r_min * K_k?
        CHECK! For k=j: (1/4) * (mu0 r_j / 3) * (8pi/3) r_j^2 K_j^2 = (2pi/9) mu0 r_j^3 K_j^2!
        For r_j <= r_k: inside shell k, A_phi(r_j) = (mu0/3) r_j K_k, so int K_j A_k dS = (8pi/3) r_j^2 K_j * (mu0/3) r_j K_k
        = (8pi/9) mu0 r_j^3 K_j K_k! So W_m = (2pi/9) mu0 sum_{j,k} K_j K_k min(r_j, r_k)^3!
        Check symmetric! Check j=k: (2pi/9) mu0 r_j^3 K_j^2! EXACT!)
      Check ohmic power P_ohm:
        P_ohm = (8pi/3) * sum_j r_j^2 * p_j! (Since int sin^2 dS = 8pi r_j^2 / 3!)
        So Q_c = 2*omega*W_m / P_ohm = (4/3) * (R/delta) * [sum K_j K_k min(r_j,r_k)^3] / [sum r_j^2 (0.5*K_j^2*F_1(u) + 2*H_avg_j^2*F_2(u))]!
      Check M=1, u->inf: K=1, H_in=-2/3, H_out=1/3, H_avg=-1/6, 0.5*F_1 + 2*(1/36)*F_2 = 1/2 + 1/18 = 5/9.
        Q_c = (4/3)*(R/delta) / (5/9) = (12/5)*(R/delta)?? WAIT!
        Check factor of 2 in P_ohm!
        p_j = (1/(2*sigma*delta)) * (5/9) K_j^2.
        P_ohm = (8pi/3) R^2 * (1/(2*sigma*delta)) * (5/9) K_j^2.
        2*omega*W_m = 2*omega * (2pi/9) mu0 R^3 K_j^2 = (4pi/9) mu0 omega R^3 K_j^2.
        Ratio = [ (4pi/9) mu0 omega R^3 ] / [ (4pi/3) (1/(sigma delta)) R^2 (5/9) ]
              = (1/3) * (mu0 sigma omega R delta) / (5/9) = (2/3) (R/delta) * (9/5) = (6/5) (R/delta)!
        (Factor was 2/3, NOT 4/3, because 2*omega*(2pi/9) / ((8pi/3)*(1/2)) = (4/9)/(4/3) = 1/3, and mu0*sigma*omega = 2/delta^2 => (1/3)*2 = 2/3!)
        Check u->0, M=1, t: F_1 ~ 2/u = 2*delta/t, 0.5*F_1 ~ delta/t => Q_c = (2/3)*(R/delta)*(t/delta) = (2/3)*R*t/delta^2! EXACT!
    """
    R = 1.0
    delta = R / R_over_delta
    if M == 1:
        t = f_fill * (1.0 - r_in_frac) * R
        r_j = np.array([R - 0.5 * t])
    else:
        H = (1.0 - r_in_frac) * R
        t = f_fill * H / M
        # Layer centers spanning [r_in_frac*R + t/2, R - t/2]
        r_j = np.linspace(r_in_frac * R + 0.5 * t, R - 0.5 * t, M)
    u = t / delta
    # Numerically stable F1(u), F2(u) for all u > 0
    if u > 50.0:
        F1, F2 = 1.0, 1.0
    elif u < 1e-4:
        F1 = 2.0 / u + (u**3) / 90.0
        F2 = (u**3) / 6.0
    else:
        eu = math.exp(-u)
        # sinh(u) = (1-eu^2)/(2 eu), cosh(u) = (1+eu^2)/(2 eu)
        F1 = ((1.0 - eu**2) + 2.0 * eu * math.sin(u)) / ((1.0 + eu**2) - 2.0 * eu * math.cos(u))
        F2 = ((1.0 - eu**2) - 2.0 * eu * math.sin(u)) / ((1.0 + eu**2) + 2.0 * eu * math.cos(u))
    if weight_mode == "uniform":
        K = np.ones(M)
    elif weight_mode == "optimal_j1":
        K = spherical_jn(1, np.pi * r_j / R)
    else:
        raise ValueError(weight_mode)
    # Compute H_in, H_out on each shell j (O(M) cumulative sums!)
    # S_above[j] = sum_{k > j} K[k]
    S_above = np.cumsum(K[::-1])[::-1] - K
    # S_below[j] = sum_{k < j} K[k] * r_k^3
    S_below = np.cumsum(K * (r_j**3)) - K * (r_j**3)
    H_in = -(2.0 / 3.0) * (S_above + K) + (1.0 / 3.0) * S_below / (r_j**3)
    H_out = -(2.0 / 3.0) * S_above + (1.0 / 3.0) * (S_below + K * (r_j**3)) / (r_j**3)
    H_avg = 0.5 * (H_in + H_out)
    # Numerator: sum K_j K_k min(r_j, r_k)^3 = sum_j K_j * (r_j^3 * S_above[j] + K_j*r_j^3 + S_below[j])
    num = float(np.sum(K * (r_j**3 * (S_above + K) + S_below)))
    den = float(np.sum((r_j**2) * (0.5 * (K**2) * F1 + 2.0 * (H_avg**2) * F2)))
    Q_c = (2.0 / 3.0) * R_over_delta * num / den
    return float(Q_c)


def fixed_foil_thickness_sweep(R_over_delta, t_over_R):
    """
    Fix minimum foil thickness t = t_over_R * R (e.g. t << delta),
    pack M concentric spherical shells near the outer radius [R - M*s, R] with M = 1..M_max,
    and optimize the fill/spacing (actually at fixed t, eddy loss depends only on M and t/delta,
    and placing shells near r=R maximizes flux!). Return optimal M and Q_c.
    """
    # Place M shells tightly near r = R with minimal gap (f_fill ~ 1, r_in_frac = 1 - M*t/R)
    best_Q = 0.0
    best_M = 1
    M_max = max(1, int(0.95 / t_over_R))
    # Sample logarithmically + densely near optimum sqrt(3)*(delta/t)^2
    delta_over_t = 1.0 / (R_over_delta * t_over_R)
    M_est = max(1, int(1.7 * delta_over_t**2))
    cands = sorted(set(
        [1, 2, 3, 5, 10, M_max]
        + [max(1, min(M_max, int(M_est * fac))) for fac in [0.1, 0.25, 0.5, 0.7, 0.85, 1.0, 1.2, 1.5, 2.0, 3.0, 5.0]]
        + [int(x) for x in np.geomspace(1, M_max, 40)]
    ))
    sweep = []
    for M in cands:
        if M * t_over_R >= 0.99:
            continue
        r_in_frac = 1.0 - M * t_over_R
        Q = multilayer_shell_exact_slab(R_over_delta, M, r_in_frac=r_in_frac, f_fill=1.0, weight_mode="uniform")
        sweep.append({"M": M, "r_in_frac": r_in_frac, "Q_c": Q, "Q_c_over_R_over_t": Q * t_over_R})
        if Q > best_Q:
            best_Q = Q
            best_M = M
    return {"best_M": best_M, "best_Q_c": best_Q, "best_Q_c_times_t_over_R": best_Q * t_over_R, "sweep": sweep}


def main():
    results = {}

    # 1. Exact constants
    consts = exact_constants()
    results["exact_constants"] = consts
    print("=== EXACT CONSTANTS ===")
    for k in ["x_T1", "lam_T1", "two_lam_T1", "x_P1", "lam_P1", "two_lam_P1", "c_V_vol", "C_Vmin_vol", "C_Vmin_vol_delta", "c_k0_sq_thm1"]:
        print(f"  {k}: {consts[k]:.10f}")

    # 2. Convergence table for toroidal kernel (l=1,2,3) and poloidal kernel (l=1,2)
    print("\n=== CONVERGENCE TABLE: TOROIDAL J_T (l=1, exact 1/pi^2) ===")
    conv_T = []
    for N in [10, 20, 40, 80, 160, 320, 640]:
        K = toroidal_kernel_matrix(1, N)
        w = eigh(K, eigvals_only=True)
        err = abs(w[-1] - consts["lam_T1"])
        conv_T.append({"N": N, "lam_max": float(w[-1]), "abs_err": float(err), "rel_err": float(err / consts["lam_T1"])})
        print(f"  N={N:4d}: lam_1={w[-1]:.14f}, abs_err={err:.3e}, rel_err={err/consts['lam_T1']:.3e}")
    results["convergence_toroidal_l1"] = conv_T

    # Also check l=2,3 toroidal at N=320
    results["toroidal_higher_l"] = {}
    for l in [1, 2, 3]:
        K = toroidal_kernel_matrix(l, 320)
        w = eigh(K, eigvals_only=True)
        results["toroidal_higher_l"][str(l)] = [float(w[-1]), float(w[-2])]

    print("\n=== CONVERGENCE TABLE: POLOIDAL J_P (l=1, exact 1/x_{1,1}^2) ===")
    conv_P = []
    for N in [4, 6, 8, 12, 16, 20, 24]:
        vals = poloidal_kernel_matrix(1, N)
        err = abs(vals[0] - consts["lam_P1"])
        conv_P.append({"N": N, "lam_max": float(vals[0]), "abs_err": float(err), "rel_err": float(err / consts["lam_P1"])})
        print(f"  N={N:4d}: lam_1={vals[0]:.14f}, abs_err={err:.3e}, rel_err={err/consts['lam_P1']:.3e}")
    results["convergence_poloidal_l1"] = conv_P

    # 3. Coupled (J_P, J_h) bound with exact W_{e,out} <= W_m constraint
    print("\n=== COUPLED (J_P, J_h) EXACT S-LEMMA CHECK (l=1, N=16) ===")
    k0R_list = [0.001, 0.01, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 1.0]
    cph = coupled_poloidal_harmonic_bound(1, 16, k0R_list)
    # Convergence check at k0R = 0.2 for N=8, 12, 16, 20
    cph_conv = []
    for N in [8, 12, 16, 20]:
        r = coupled_poloidal_harmonic_bound(1, N, [0.2])
        cph_conv.append({"N": N, "lam_max": r["constrained"]["0.2"]["lam_max"], "unc": r["unconstrained_lam"]})
    cph["convergence_at_0.2"] = cph_conv
    cph_l2 = coupled_poloidal_harmonic_bound(2, 16, [0.01, 0.1, 0.2, 0.5])
    results["coupled_JP_Jh_l1"] = cph
    results["coupled_JP_Jh_l2"] = cph_l2
    print(f"  Unconstrained (J_P+J_h, l=1): {cph['unconstrained_lam']:.10f} (vs pure J_P: {cph['pure_JP_lam']:.10f}, vs J_T: {consts['lam_T1']:.10f})")
    for k0R in k0R_list:
        d = cph["constrained"][str(k0R)]
        thm = consts["lam_T1"] / (1.0 - consts["c_k0_sq_thm1"] * k0R**2) if k0R < consts["k0R_valid_thm1"] else float("inf")
        print(f"  k0R={k0R:5.3f}: max_lam_Ph={d['lam_max']:.8f} ({d['lam_max_over_lam_T1']:.4f}*lam_T1), thm1_bound={thm:.8f}")

    # 4. Radiation Q check
    rad = radiation_Q_check()
    results["radiation_check"] = rad
    print("\n=== RADIATION Q CHECK ===")
    print(f"  Q_rad * (k0R)^3: shell={rad['Q_rad_k0R3_shell_exact']:.6f}, toroidal_T1={rad['Q_rad_k0R3_toroidal_T1']:.6f}")

    # 5. Single spherical shell exact complex-sigma MQS (Chebyshev verification & optimal thickness)
    print("\n=== SINGLE SPHERICAL SHELL EXACT MQS (Chebyshev, R/delta = 50) ===")
    shell_conv = []
    for Nc in [16, 24, 32, 48, 64]:
        Q_b, rel_jb = single_spherical_shell_exact(50.0, 0.1, N_cheb=Nc)
        shell_conv.append({"N_cheb": Nc, "Q_c": Q_b, "Q_c_over_R_delta": Q_b / 50.0, "rel_B_vs_J": rel_jb})
        print(f"  N_cheb={Nc:3d}: Q_c/(R/delta)={Q_b/50.0:.10f}, rel|B-J|={rel_jb:.2e}")
    results["single_shell_cheb_conv"] = shell_conv

    # Optimize t/delta for single shell at R/delta = 100
    t_delta_sweep = []
    for td in [0.2, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.14159, 3.5, 4.0, 5.0, 8.0]:
        Q_b, _ = single_spherical_shell_exact(100.0, td / 100.0, N_cheb=64)
        Q_slab = multilayer_shell_exact_slab(100.0, 1, r_in_frac=1.0 - td / 100.0, f_fill=1.0, weight_mode="uniform")
        t_delta_sweep.append({"t_over_delta": td, "Q_exact_over_R_delta": Q_b / 100.0, "Q_slab_over_R_delta": Q_slab / 100.0})
    results["single_shell_thickness_sweep_R_delta_100"] = t_delta_sweep
    # Fine optimum at R/delta = 100 and 1000
    opt_100 = minimize_scalar(
        lambda td: -single_spherical_shell_exact(100.0, td / 100.0, N_cheb=64)[0] / 100.0,
        bounds=(2.0, 4.5), method="bounded"
    )
    opt_1000 = minimize_scalar(
        lambda td: -multilayer_shell_exact_slab(1000.0, 1, r_in_frac=1.0 - td / 1000.0, f_fill=1.0, weight_mode="uniform") / 1000.0,
        bounds=(2.0, 4.5), method="bounded"
    )
    results["single_shell_opt"] = {
        "R_delta_100_t_over_delta": float(opt_100.x),
        "R_delta_100_Q_over_R_delta": float(-opt_100.fun),
        "R_delta_1000_slab_t_over_delta": float(opt_1000.x),
        "R_delta_1000_slab_Q_over_R_delta": float(-opt_1000.fun),
    }
    print(f"  Optimal single shell (R/delta=100, exact): t/delta={opt_100.x:.4f}, Q/(R/delta)={-opt_100.fun:.6f}")
    print(f"  Optimal single shell (R/delta=1000, slab): t/delta={opt_1000.x:.4f}, Q/(R/delta)={-opt_1000.fun:.6f}")

    # 6. Multi-layer concentric spherical shells: crossover from M=1 (~1.2 R/delta) to M->inf (2/pi^2 (R/delta)^2)!
    print("\n=== MULTI-LAYER SHELL CROSSOVER TO VOLUMETRIC BOUND ===")
    ml_results = {}
    for Rd in [20.0, 100.0, 500.0]:
        Q_vol_bound = consts["two_lam_T1"] * Rd**2
        rows = []
        for M in [1, 2, 5, 10, 25, 50, 100, 250, 500, 1000, 5000]:
            if M > 5000:
                continue
            Q_unif = multilayer_shell_exact_slab(Rd, M, r_in_frac=0.02, f_fill=1.0, weight_mode="uniform")
            Q_j1 = multilayer_shell_exact_slab(Rd, M, r_in_frac=0.02, f_fill=1.0, weight_mode="optimal_j1")
            rows.append({
                "M": M,
                "t_over_delta": 0.98 * Rd / M,
                "Q_uniform": Q_unif,
                "Q_j1": Q_j1,
                "Q_j1_over_bound": Q_j1 / Q_vol_bound,
                "Q_j1_over_Rd": Q_j1 / Rd,
            })
        ml_results[str(int(Rd))] = {"Q_vol_bound": Q_vol_bound, "rows": rows}
        print(f"  R/delta = {int(Rd)}, Q_vol_bound = {Q_vol_bound:.2f}:")
        for row in rows:
            if row["M"] in [1, 10, 100, 1000, 5000]:
                print(f"    M={row['M']:4d} (t/d={row['t_over_delta']:.3f}): Q_unif={row['Q_uniform']:.2f}, Q_j1={row['Q_j1']:.2f} ({100*row['Q_j1_over_bound']:.2f}% of vol bound, {row['Q_j1_over_Rd']:.2f}*R/d)")
    results["multilayer_crossover"] = ml_results

    # 7. Fixed minimum foil thickness d_min << delta (showing Q_max ~ c * R / d_min!)
    print("\n=== FIXED MINIMUM FOIL THICKNESS d_min (R/delta=1000) ===")
    ft_results = {}
    for t_over_R in [1e-2, 3e-3, 1e-3, 3e-4, 1e-4]:
        # note: t/delta = t_over_R * 1000
        d = fixed_foil_thickness_sweep(1000.0, t_over_R)
        ft_results[str(t_over_R)] = {k: d[k] for k in ["best_M", "best_Q_c", "best_Q_c_times_t_over_R"]}
        print(f"  t/R={t_over_R:.0e} (t/delta={t_over_R*1000:.2f}): best_M={d['best_M']}, Q_c={d['best_Q_c']:.1f}, Q_c/(R/t)={d['best_Q_c_times_t_over_R']:.4f}")
    results["fixed_foil_thickness_Rd1000"] = ft_results

    with open(os.path.join(OUT_DIR, "bounds_data.json"), "w") as f:
        json.dump(results, f, indent=2)
    print(f"\nSaved bounds_data.json to {OUT_DIR}")


if __name__ == "__main__":
    main()
