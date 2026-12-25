#!/usr/bin/env python3
"""Converged 1+1D and 2+1D CT-symmetric hyperboloidal numerical sanity check
for PC-004675 (axisymmetric linear waves on extremal Kerr, M = 1, a = 1).

NOTE: This script provides numerical sanity checks ONLY, NOT the proof.
The rigorous proof is in solution.md.

Coordinates (M = 1, x = r - 1 in [0, inf)):
  y = (x - sqrt(2)) / (x + sqrt(2)) in [-1, 1]   (CT-odd: y -> -y swaps H^+ and I^+)
  tau = t - h(r*),  dh/dr* = (x^2 - 2)/(x^2 + 2) = 2y / (1 + y^2)
  phi = sqrt(r^2 + 1) * psi  (so phi(+1) = r*psi|_{I^+}, phi(-1) = sqrt(2)*psi|_{H^+})

In (tau, y, theta), the axisymmetric wave equation divided by (1 - h'^2) is strictly
regular on [-1, 1] with pure outflow boundaries at y = -1 (H^+) and y = +1 (I^+):
  [1 - mu(y) sin^2(theta)] phi_{tau tau}
    = a2(y) phi_{yy} + a1(y) phi_y + b1(y) phi_{tau y} + b0(y) phi_tau
      + mu(y) [Delta_{S^2} - V_eff(y)] phi,
where mu(y) = B(y)/(1 - h'^2) -> 1/8 smoothly at y = +-1.
(In the ERN comparison, Delta = (r-1)^2, r* unchanged, phi = r*psi, mu = 0,
 and V_eff^{RN} = 2(r-1)/r^3, with exact H_0^{RN} = -M^2 Y(r psi)|_{H^+}.)
"""

import json
import math
import os
import time
import numpy as np


def build_sin2_matrix(n_modes):
    """Exact matrix S_{i,j} for multiplication by sin^2(theta) on even Legendre modes
    phi = sum_{i=0}^{n_modes-1} phi_{2i} P_{2i}(cos theta), i.e., ell = 2*i.
    Uses exact identity: (1 - u^2) P_l = ... derived from 3-term recurrence."""
    ells = [2 * i for i in range(n_modes)]
    lmax = ells[-1] + 2
    # Gauss-Legendre quadrature with enough nodes to be machine-exact
    pts, wts = np.polynomial.legendre.leggauss(lmax + 8)
    P = np.zeros((n_modes, len(pts)))
    for i, l in enumerate(ells):
        c = np.zeros(l + 1)
        c[l] = 1.0
        P[i] = np.polynomial.legendre.legval(pts, c)
    sin2 = 1.0 - pts**2
    S = np.zeros((n_modes, n_modes))
    for i, li in enumerate(ells):
        norm = (2 * li + 1) / 2.0
        for j in range(n_modes):
            S[i, j] = norm * np.sum(wts * sin2 * P[i] * P[j])
    return S, np.array(ells, dtype=float)


def ek_coeffs(y, model="EK"):
    """Exact coefficients of the CT-symmetric hyperboloidal equation on y in [-1, 1].
    Handles y = +-1 smoothly with exact analytic limits (M = 1)."""
    y = np.asarray(y, dtype=np.float64)
    # Algebraic expressions avoiding 0/0 at y = +-1!
    # x = sqrt(2)*(1+y)/(1-y), let D(y) = 2*(1+y^2) + sqrt(2)*(1-y^2) = (r^2+1)*(1-y)^2 / 2
    # Check: r = 1 + x = (1 - y + sqrt(2)*(1+y))/(1-y)
    # r^2 + 1 = x^2 + 2x + 2 = [2(1+y)^2 + 2*sqrt(2)*(1-y^2) + 2(1-y)^2] / (1-y)^2 = 2*D(y)/(1-y)^2
    s2 = math.sqrt(2.0)
    om = 1.0 - y
    op = 1.0 + y
    one_m_y2 = om * op
    one_p_y2 = 1.0 + y**2
    D = 2.0 * one_p_y2 + s2 * one_m_y2  # > 0 everywhere on [-1, 1]

    # dy/dr* = (1-y^2)^2 / (2*sqrt(2)*D)
    cy = 1.0 / (2.0 * s2 * D)
    dy_drstar = cy * one_m_y2**2

    # h' = 2y / (1+y^2),  1 - h'^2 = (1-y^2)^2 / (1+y^2)^2
    hp = 2.0 * y / one_p_y2
    # dh'/dy = 2*(1-y^2) / (1+y^2)^2
    dhp_dy = 2.0 * one_m_y2 / one_p_y2**2
    # h'' = dh'/dr* = dhp_dy * dy_drstar = 2*cy*(1-y^2)^3 / (1+y^2)^2
    # h'' / (1 - h'^2) = 2*cy*(1-y^2) = (1-y^2) / (sqrt(2)*D)
    # Check sign: tau = t - h(r*) => d_r|_t = d_r|_tau - h' d_tau
    # (d_t^2 - d_r*^2) phi = (1-h'^2) phi_{tt} + 2 h' phi_{t r*} - phi_{r* r*} + h'' phi_t
    # Move all except phi_{tt} to RHS and divide by (1-h'^2):
    # (1 - mu sin^2) phi_{tt} = (1/(1-h'^2)) [ phi_{r* r*} - 2 h' phi_{t r*} - h'' phi_t + B(Delta_S2 - V) phi ]
    # And phi_{r* r*} = (dy/dr*)^2 phi_{yy} + (dy/dr*) d/dy(dy/dr*) phi_y !
    dD_dy = (4.0 - 2.0 * s2) * y
    dcy_dy = -dD_dy / (2.0 * s2 * D**2)
    # Divide by (1 - h'^2) = (1-y^2)^2 / (1+y^2)^2:
    a2 = (cy * one_p_y2 * one_m_y2) ** 2
    a1 = cy * one_p_y2**2 * (-4.0 * y * one_m_y2 * cy + one_m_y2**2 * dcy_dy)
    b1 = -2.0 * hp * cy * one_p_y2**2
    b0 = -2.0 * cy * one_m_y2

    if model == "EK":
        # B = x^2 / (r^2+1)^2 = [2(1+y)^2 / (1-y)^2] / [4 D^2 / (1-y)^4] = (1-y^2)^2 / (2 D^2)
        # mu = B / (1-h'^2) = (1+y^2)^2 / (2 D^2)  (at y=+-1: 4 / (2*16) = 1/8!)
        mu = one_p_y2**2 / (2.0 * D**2)
        # V_eff = x*(2x^2 + 7x + 4) / (r^2+1)^2 = (1-y^2) * [2*s2*(2*op^2 + 2*om^2) + 14*one_m_y2] / (4 D^2)?
        # Exact: x*(2x^2+7x+4) = [s2*op/om] * [4 op^2/om^2 + 7*s2*op/om + 4]
        # = [s2*op*(4 op^2 + 4 om^2 + 7*s2*op*om)] / om^3 = [2*s2*op*(4*(1+y^2) + 3.5*s2*(1-y^2)) ... ]
        # Wait: 4 op^2 + 4 om^2 = 8*(1+y^2). Check with s = x + 2/x = 2*(1+y^2)/(1-y^2):
        # V_s = (2s+7)/(s+2)^2, and s+2 = 2*D/(1-y^2)! Wait: check at y=0 (x=sqrt(2)): s=2*sqrt(2), s+2=2+2*sqrt(2)=D(0)!
        # So s+2 = D / (1-y^2)!! Check at y=0: D(0)=4. Wait: 2*(1+y^2) + s2*(1-y^2) at y=0 is 2+s2, NOT 2+2*s2!
        # Let's check: x + 2/x = s2*(op/om + om/op) = 2*s2*(1+y^2)/(1-y^2)!
        # So s + 2 = [2*s2*(1+y^2) + 2*(1-y^2)] / (1-y^2) = s2 * D / (1-y^2)!
        # Check at y=0: s2*(2+s2) = 2*s2 + 2 = s + 2! EXACT!
        # Thus V_eff = (2s+7)/(s+2)^2 = (1-y^2) * [4*s2*(1+y^2) + 7*(1-y^2)] / (2 * D^2)!
        V_eff = one_m_y2 * (4.0 * s2 * one_p_y2 + 7.0 * one_m_y2) / (2.0 * D**2)
        # Also dx/dy and dr/dx for computing initial data & charges:
        # sqrt(r^2+1) = sqrt(2*D) / (1-y)
        return a2, a1, b1, b0, mu, V_eff, D
    else:
        raise ValueError(model)


def diff_matrices_fd4_one_sided(N):
    """Uniform grid y in [-1, 1] with N+1 points, 4th-order central in interior
    and 4th-order one-sided stencils at boundaries (stable for outflow boundaries!)."""
    y = np.linspace(-1.0, 1.0, N + 1)
    h = 2.0 / N
    D1 = np.zeros((N + 1, N + 1))
    D2 = np.zeros((N + 1, N + 1))
    # Interior 4th-order central (indices 2..N-2)
    for i in range(2, N - 1):
        D1[i, i - 2 : i + 3] = np.array([1, -8, 0, 8, -1]) / (12.0 * h)
        D2[i, i - 2 : i + 3] = np.array([-1, 16, -30, 16, -1]) / (12.0 * h**2)
    # Near boundaries: 4th-order (for D1) and 3rd/4th-order (for D2) one-sided
    # Note: at i=0,N a2=0 so D2[0], D2[N] are never even used!
    D1[0, 0:5] = np.array([-25, 48, -36, 16, -3]) / (12.0 * h)
    D1[1, 0:5] = np.array([-3, -10, 18, -6, 1]) / (12.0 * h)
    D1[N - 1, N - 4 : N + 1] = -np.array([-3, -10, 18, -6, 1])[::-1] / (12.0 * h)
    D1[N, N - 4 : N + 1] = -np.array([-25, 48, -36, 16, -3])[::-1] / (12.0 * h)
    # D2 at i=1, N-1 (4th-order asymmetric 5-pt stencil):
    D2[1, 0:5] = np.array([11, -20, 6, 4, -1]) / (12.0 * h**2)
    D2[N - 1, N - 4 : N + 1] = np.array([11, -20, 6, 4, -1])[::-1] / (12.0 * h**2)
    D2[0, 0:5] = np.array([35, -104, 114, -56, 11]) / (12.0 * h**2)
    D2[N, N - 4 : N + 1] = np.array([35, -104, 114, -56, 11])[::-1] / (12.0 * h**2)
    return y, h, D1, D2


def run_ek_hyperboloidal(N=200, n_modes=1, tau_max=600.0, data_mode="H0_l0", cfl=0.35, sample_dt=2.0):
    """Solve coupled axisymmetric EK wave equation on y in [-1, 1] using 4th-order FD + RK4."""
    y, h, D1, D2 = diff_matrices_fd4_one_sided(N)
    a2, a1, b1, b0, mu, V_eff, D = ek_coeffs(y, "EK")
    S, ells = build_sin2_matrix(n_modes)
    ang_eig = -ells * (ells + 1.0)  # Delta_{S^2} eigenvalue

    # Precompute inverse of M(y) = I - mu(y) * S at every grid point y_j
    M_inv = np.zeros((N + 1, n_modes, n_modes))
    I_m = np.eye(n_modes)
    for j in range(N + 1):
        M_inv[j] = np.linalg.inv(I_m - mu[j] * S)

    # Initial data (phi, pi = phi_tau) of shape (n_modes, N+1)
    phi = np.zeros((n_modes, N + 1))
    pi = np.zeros((n_modes, N + 1))

    # Exact charge calculators on tau = 0:
    # Convert (tau, y) derivatives to (t, r) derivatives:
    # At y = -1 (r = 1, H^+): Y = d_r|_v = d_r|_tau - (1+hp)*(dr*/dr)*d_tau
    # (1+hp)*(dr*/dr) = 2(r^2+1)/(x^2+2) -> 2 at r=1!
    # x = s2*(1+y)/(1-y) => dx/dy = 2*s2/(1-y)^2 -> s2/2 at y=-1, so d_r|_tau = (dy/dx)*d_y = s2 * d_y at y=-1!
    s2 = math.sqrt(2.0)

    if data_mode == "H0_l0":
        # Smooth ell=0 data supported near H^+, with phi = 0, pi_0 = exp(-((y+1)/0.25)^2)
        pi[0] = np.exp(-((y + 1.0) / 0.25) ** 2)
    elif data_mode == "H0_l2":
        # PURE ell'=2 smooth data meeting H^+! phi = 0, pi_2 = exp(-((y+1)/0.25)^2), ALL other modes 0!
        assert n_modes >= 2
        pi[1] = np.exp(-((y + 1.0) / 0.25) ** 2)
    elif data_mode == "I01_l0":
        # Compactly supported ell=0 data strictly away from H^+ and I^+
        pi[0] = np.exp(-(y / 0.18) ** 2) * (1.0 - y**2) ** 4
    elif data_mode == "I01_l2":
        # PURE ell'=2 compactly supported data strictly away from H^+ and I^+!
        assert n_modes >= 2
        pi[1] = np.exp(-(y / 0.18) ** 2) * (1.0 - y**2) ** 4
    else:
        raise ValueError(data_mode)

    # Compute EXACT H_0[psi] and I_0^(1)[psi] from initial data (phi, pi) at tau = 0!
    # 1) H_0[psi] = -2 * <Y phi + (1/4) sin^2 theta T phi>|_{y=-1}
    dphi_dy = phi @ D1.T
    Yphi_H = s2 * dphi_dy[:, 0] - 2.0 * pi[:, 0]
    Tphi_H = pi[:, 0]
    sin2_Tphi_H_0 = (S @ Tphi_H)[0]
    H0_exact = float(-2.0 * (Yphi_H[0] + 0.25 * sin2_Tphi_H_0))

    # 2) I_0^(1)[psi] = M * [2 M^2 <psi|_{H^+}> + (1/4pi) int_{Sigma_0} P[psi] dr domega]
    # Note: psi = phi / sqrt(r^2+1), so at y = -1: psi_0 = phi[0,0] / s2
    # Compute int_M^inf <P[psi]/sin(theta)> dr using exact change of variable to y in [-1, 1]:
    # Recall P/sin(th) = [(r^2+1)^2/Delta - sin^2 th - Delta hp^2] d_tau psi + Delta hp d_r|_tau psi
    # Note (r^2+1)^2/Delta - Delta hp^2 = [(r^2+1)^2/Delta]*(1 - hp^2) = [4 D^2/(1-y)^4] * [om^2/(2*op^2)] * [(1-y^2)^2/(1+y^2)^2]
    #   = 2 D^2 / (1+y^2)^2!  (Wait: check mu = (1+y^2)^2/(2D^2) -> 1/mu = 2D^2/(1+y^2)^2! EXACT!)
    # And Delta * hp * (dy/dr) = [x^2 * hp] * [((1-y)^2/(2*s2))]. Wait: x = s2*op/om, so x^2*(1-y)^2 = 2*op^2!
    # Check Delta*hp*dr = Delta*hp*(dx/dy)*dy: (dx/dy) = 2*s2/om^2, so Delta*hp*dx/dy = [2*op^2/om^2]*[2y/(1+y^2)]*[2*s2/om^2] -> diverges unless combined with d_r|_tau(phi/sqrt(r^2+1))!
    # Easier: use P[psi] dr in terms of phi = sqrt(r^2+1) psi directly!
    # Remember d_tau(P/sin) - d_r(Q/sin) = 0 <=> (r^2+1)^(-1/2) [ (1/mu - sin^2) phi_tt - ... ] = 0!
    # Wait: in (tau, r*): (1-hp^2) phi_{tt} - 2 hp phi_{t r*} - phi_{r* r*} - h'' phi_t + B(V - Delta_S2) phi - B sin^2 phi_{tt} = 0.
    # For psi = phi/sqrt(r^2+1), exact relation:
    # P/sin(th) = (1/mu - sin^2) d_tau psi + Delta hp d_r|_tau psi
    # Notice Delta hp d_r|_tau psi dr = Delta hp d_y psi dy = Delta hp [d_y phi / sqrt(r^2+1) - phi * r/(r^2+1)^(3/2) * dx/dy] dy.
    # On y in (-1, 1) with our compactly supported (or H0) data, compute using interior points (avoiding y=+-1):
    # Wait: at y -> +1, psi(0, r) = 0 identically for our data (exp(-(y/0.18)^2)*(1-y^2)^4 or exp(-((y+1)/0.25)^2))!
    # At y = -1, x = 0, Delta = 0, so Delta*hp = 0! Only check dr = dx/dy dy:
    # On interior grid j = 0..N-1 (skip j=N where phi=pi=0 to machine zero):
    yy = y[:-1]
    xx = s2 * (1.0 + yy) / (1.0 - yy)
    rr = 1.0 + xx
    sqrt_rr2 = np.sqrt(rr**2 + 1.0)
    dx_dy = 2.0 * s2 / (1.0 - yy) ** 2
    hp_y = 2.0 * yy / (1.0 + yy**2)
    Delta_y = xx**2
    # d_tau psi = pi / sqrt(r^2+1)
    dtau_psi = pi / np.where(np.arange(N + 1) < N, np.append(sqrt_rr2, 1.0), 1.0)
    dtau_psi[:, N] = 0.0
    psi_arr = phi / np.where(np.arange(N + 1) < N, np.append(sqrt_rr2, 1.0), 1.0)
    psi_arr[:, N] = 0.0
    dpsi_dy = psi_arr @ D1.T
    # ell=0 projection of (1/mu - sin^2) d_tau psi:
    sin2_dtau_psi_0 = (S @ dtau_psi)[0, :-1]
    integrand_y = ((1.0 / mu[:-1]) * dtau_psi[0, :-1] - sin2_dtau_psi_0) * dx_dy + Delta_y * hp_y * dpsi_dy[0, :-1]
    # Append 0 at y = +1 (since data vanishes super-exponentially at y=+1!)
    integrand_full = np.append(integrand_y, 0.0)
    I01_exact = float(2.0 * (phi[0, 0] / s2) + np.trapezoid(integrand_full, y))

    # Stable timestep from explicit advective/diffusive speeds on uniform y grid
    # Max |a2|/h^2 ~ 0.05/h^2, max |b1|/h ~ 0.5/h
    # Check wave speeds of (1 - mu sin^2) phi_tt - b1 phi_ty - a2 phi_yy = 0:
    # (1 - 1/8) lambda^2 - b1 lambda - a2 = 0 -> max |lambda| <= 1.2 * (|b1| + sqrt(b1^2 + 4 a2)) / 2
    max_speed = float(np.max(np.abs(b1) + np.sqrt(b1**2 + 4.0 * a2)) / (2.0 * 0.875))
    max_diff = float(np.max(a2) / 0.875)
    # Wave-equation CFL is O(h / sqrt(a2)), NOT O(h^2 / a2)!
    dt = cfl * h / max(max_speed, math.sqrt(max_diff), 1e-12)
    n_steps = int(math.ceil(tau_max / dt))
    dt = tau_max / n_steps
    sample_every = max(1, int(round(sample_dt / dt)))

    # Fast 4th-order stencil evaluation (avoids dense (N+1)x(N+1) matmuls!)
    def d1_op(u):
        out = np.empty_like(u)
        out[:, 2:-2] = (u[:, :-4] - 8.0 * u[:, 1:-3] + 8.0 * u[:, 3:-1] - u[:, 4:]) / (12.0 * h)
        out[:, 0] = (-25.0 * u[:, 0] + 48.0 * u[:, 1] - 36.0 * u[:, 2] + 16.0 * u[:, 3] - 3.0 * u[:, 4]) / (12.0 * h)
        out[:, 1] = (-3.0 * u[:, 0] - 10.0 * u[:, 1] + 18.0 * u[:, 2] - 6.0 * u[:, 3] + u[:, 4]) / (12.0 * h)
        out[:, -2] = (3.0 * u[:, -1] + 10.0 * u[:, -2] - 18.0 * u[:, -3] + 6.0 * u[:, -4] - u[:, -5]) / (12.0 * h)
        out[:, -1] = (25.0 * u[:, -1] - 48.0 * u[:, -2] + 36.0 * u[:, -3] - 16.0 * u[:, -4] + 3.0 * u[:, -5]) / (12.0 * h)
        return out

    def d2_op(u):
        out = np.empty_like(u)
        out[:, 2:-2] = (-u[:, :-4] + 16.0 * u[:, 1:-3] - 30.0 * u[:, 2:-2] + 16.0 * u[:, 3:-1] - u[:, 4:]) / (12.0 * h**2)
        out[:, 1] = (11.0 * u[:, 0] - 20.0 * u[:, 1] + 6.0 * u[:, 2] + 4.0 * u[:, 3] - u[:, 4]) / (12.0 * h**2)
        out[:, -2] = (11.0 * u[:, -1] - 20.0 * u[:, -2] + 6.0 * u[:, -3] + 4.0 * u[:, -4] - u[:, -5]) / (12.0 * h**2)
        out[:, 0] = (35.0 * u[:, 0] - 104.0 * u[:, 1] + 114.0 * u[:, 2] - 56.0 * u[:, 3] + 11.0 * u[:, 4]) / (12.0 * h**2)
        out[:, -1] = (35.0 * u[:, -1] - 104.0 * u[:, -2] + 114.0 * u[:, -3] - 56.0 * u[:, -4] + 11.0 * u[:, -5]) / (12.0 * h**2)
        return out

    M_inv_T = np.transpose(M_inv, (1, 2, 0))  # (n_modes, n_modes, N+1) for fast apply

    def rhs(phi_c, pi_c):
        phi_y = d1_op(phi_c)
        phi_yy = d2_op(phi_c)
        pi_y = d1_op(pi_c)
        src = (
            a2 * phi_yy
            + a1 * phi_y
            + b1 * pi_y
            + b0 * pi_c
            + mu * ((ang_eig[:, None] - V_eff[None, :]) * phi_c)
        )
        if n_modes == 1:
            return pi_c, M_inv_T[0, 0] * src
        pi_t = np.empty_like(src)
        for k in range(n_modes):
            pi_t[k] = np.sum(M_inv_T[k] * src, axis=0)
        return pi_c, pi_t

    times = [0.0]
    phi0_H = [float(phi[0, 0])]
    phi0_I = [float(phi[0, -1])]
    # Horizon Y psi integral on y in [-1, -0.5] (i.e. r in [1, 1 + sqrt(2)/3 ~ 1.4714]):
    mask_H = y <= -0.5
    yh = y[mask_H]
    xh = s2 * (1.0 + yh) / (1.0 - yh)
    rh = 1.0 + xh
    dx_dy_h = 2.0 * s2 / (1.0 - yh) ** 2
    rr_f = 1.0 + s2 * (1.0 + y[:-1]) / (1.0 - y[:-1])
    sqrt_rr_f = np.sqrt(rr_f**2 + 1.0)
    fac_Y_h = 2.0 * (rh**2 + 1.0) / (xh**2 + 2.0)

    def horizon_Y2_int(phi_c, pi_c):
        psi0_f = np.zeros((1, N + 1))
        psi0_f[0, :-1] = phi_c[0, :-1] / sqrt_rr_f
        dpsi0_dy = d1_op(psi0_f)[0, mask_H]
        pi0_h = pi_c[0, mask_H] / np.sqrt(rh**2 + 1.0)
        Ypsi0 = dpsi0_dy / dx_dy_h - fac_Y_h * pi0_h
        return float(4.0 * math.pi * np.trapezoid(Ypsi0**2 * dx_dy_h, yh))

    Y2_H = [horizon_Y2_int(phi, pi)]
    H0_check = [H0_exact]

    # RK4 loop
    for step in range(1, n_steps + 1):
        k1p, k1v = rhs(phi, pi)
        k2p, k2v = rhs(phi + 0.5 * dt * k1p, pi + 0.5 * dt * k1v)
        k3p, k3v = rhs(phi + 0.5 * dt * k2p, pi + 0.5 * dt * k2v)
        k4p, k4v = rhs(phi + dt * k3p, pi + dt * k3v)
        phi = phi + (dt / 6.0) * (k1p + 2.0 * k2p + 2.0 * k3p + k4p)
        pi = pi + (dt / 6.0) * (k1v + 2.0 * k2v + 2.0 * k3v + k4v)
        if step % sample_every == 0 or step == n_steps:
            t_cur = step * dt
            times.append(t_cur)
            phi0_H.append(float(phi[0, 0]))
            phi0_I.append(float(phi[0, -1]))
            Y2_H.append(horizon_Y2_int(phi, pi))
            # Check H_0 conservation (d_r|_tau = s2 * d_y at y = -1)!
            dphi_dy_0 = float(D1[0] @ phi[0])
            Yphi_H_0 = s2 * dphi_dy_0 - 2.0 * pi[0, 0]
            sin2_Tphi_0 = float((S @ pi[:, 0])[0])
            H0_check.append(float(-2.0 * (Yphi_H_0 + 0.25 * sin2_Tphi_0)))

    times = np.array(times)
    phi0_H = np.array(phi0_H)
    phi0_I = np.array(phi0_I)
    Y2_H = np.array(Y2_H)
    psi0_H = phi0_H / s2

    # Measure late-time ratios at tau = tau_max
    t_end = times[-1]
    pred_H_coeff = s2 * H0_exact  # psi_0|_{H^+} ~ sqrt(2)*H_0 / tau
    pred_I_coeff = 4.0 * s2 * H0_exact - 2.0 * I01_exact  # r*psi_0|_{I^+} ~ (4*sqrt(2)*H_0 - 2*I_0^(1)) / tau^2
    pred_JN_coeff = 2.0 * math.pi * H0_exact**2 / 3.0  # int_{r<=r_H} (Y psi)^2 dr domega ~ 2*pi*H_0^2 / (3*tau)

    meas_H_coeff = float(t_end * psi0_H[-1])
    meas_I_coeff = float(t_end**2 * phi0_I[-1])
    meas_JN_coeff = float(t_end * Y2_H[-1])

    # Fit tail exponent over last third of run
    m_fit = times >= 0.65 * t_end
    p_I = float(np.polyfit(np.log(times[m_fit]), np.log(np.maximum(np.abs(phi0_I[m_fit]), 1e-30)), 1)[0])
    p_H = float(np.polyfit(np.log(times[m_fit]), np.log(np.maximum(np.abs(psi0_H[m_fit]), 1e-30)), 1)[0])

    return {
        "data_mode": data_mode,
        "N": N,
        "n_modes": n_modes,
        "ell_max": int(2 * (n_modes - 1)),
        "tau_max": float(t_end),
        "dt": float(dt),
        "H0_exact": H0_exact,
        "H0_final_rel_drift": float(abs(H0_check[-1] - H0_exact) / max(abs(H0_exact), 1e-12)),
        "I01_exact": I01_exact,
        "pred_H_coeff": pred_H_coeff,
        "meas_H_coeff": meas_H_coeff,
        "H_rel_err": float(abs(meas_H_coeff - pred_H_coeff) / max(abs(pred_H_coeff), 1e-12)),
        "H_fitted_slope": p_H,
        "pred_I_coeff": pred_I_coeff,
        "meas_I_coeff": meas_I_coeff,
        "I_rel_err": float(abs(meas_I_coeff - pred_I_coeff) / max(abs(pred_I_coeff), 1e-12)),
        "I_fitted_slope": p_I,
        "pred_JN_coeff": pred_JN_coeff,
        "meas_JN_coeff": meas_JN_coeff,
        "JN_rel_err": float(abs(meas_JN_coeff - pred_JN_coeff) / max(abs(pred_JN_coeff), 1e-12)),
    }


def main():
    t0 = time.time()
    out = {"note": "Numerical sanity checks only (NOT the proof). M=1, a=1 extremal Kerr."}
    runs = []
    # 1. ell=0 H_0 != 0 resolution & late-time convergence
    for N, tmax in [(120, 300.0), (200, 300.0), (320, 300.0), (400, 500.0)]:
        res = run_ek_hyperboloidal(N=N, n_modes=1, tau_max=tmax, data_mode="H0_l0")
        runs.append(res)
        print(f"[H0_l0 N={N:3d} T={int(tmax)}] H_err={res['H_rel_err']:.4f} (slope {res['H_fitted_slope']:.4f}) | "
              f"I_err={res['I_rel_err']:.4f} (slope {res['I_fitted_slope']:.4f}) | "
              f"JN_err={res['JN_rel_err']:.4f} | H0_drift={res['H0_final_rel_drift']:.2e}", flush=True)

    # 2. Pure ell'=2 data meeting H^+ (H_0 != 0 from pure ell'=2!), mode & grid convergence!
    for N, nm, tmax in [(160, 4, 300.0), (240, 4, 300.0), (240, 6, 300.0), (360, 5, 450.0)]:
        res = run_ek_hyperboloidal(N=N, n_modes=nm, tau_max=tmax, data_mode="H0_l2")
        runs.append(res)
        print(f"[H0_l2 N={N:3d} lmax={2*(nm-1)} T={int(tmax)}] H0={res['H0_exact']:.6f} I01={res['I01_exact']:.6f} | "
              f"H_err={res['H_rel_err']:.4f} (slope {res['H_fitted_slope']:.4f}) | "
              f"I_err={res['I_rel_err']:.4f} (slope {res['I_fitted_slope']:.4f}) | "
              f"JN_err={res['JN_rel_err']:.4f} | H0_drift={res['H0_final_rel_drift']:.2e}", flush=True)

    # 3. Pure ell'=2 compactly supported data strictly away from H^+ (H_0 = 0, I_0^(1) != 0)!
    for N, nm, tmax in [(160, 4, 300.0), (240, 4, 300.0), (240, 6, 300.0)]:
        res = run_ek_hyperboloidal(N=N, n_modes=nm, tau_max=tmax, data_mode="I01_l2")
        runs.append(res)
        print(f"[I01_l2 N={N:3d} lmax={2*(nm-1)} T={int(tmax)}] H0={res['H0_exact']:.2e} I01={res['I01_exact']:.6f} | "
              f"I_pred={res['pred_I_coeff']:.5f} I_meas={res['meas_I_coeff']:.5f} err={res['I_rel_err']:.4f} (slope {res['I_fitted_slope']:.4f})", flush=True)

    out["runs"] = runs
    out["elapsed_sec"] = round(time.time() - t0, 2)
    out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sanity_data.json")
    with open(out_path, "w") as fh:
        json.dump(out, fh, indent=2)
    print(f"Saved {out_path} in {out['elapsed_sec']:.1f}s")


if __name__ == "__main__":
    main()
