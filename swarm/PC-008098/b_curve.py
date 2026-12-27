"""Exact 1D radial ODE for isolated R^3 non-BPS 't Hooft-Polyakov monopole B(beta)
and 2D axisymmetric charge-2 monopole energy B_2(beta) (for orbifold w=2 fission barrier).

Dimensionless units: m_W = g_{5,2} * v_5 = 1, v_5 = 1, g_{5,2} = 1, beta = m_rho / m_W.
Potential: V(phi) = (beta^2 / 8) * (|phi|^2 - 1)^2.
BPS tension: T_M^BPS = 4 * pi * m_W / g_{5,2}^2 -> tilde_mu_BPS = 4 * pi, B_1(0) = 1.
Charge-2 BPS tension: tilde_mu_BPS^(2) = 8 * pi -> B_2(0) = 2.
"""
import json
import os
import numpy as np
from scipy.integrate import solve_bvp
from scipy.optimize import minimize


def solve_isolated_b1(beta, r_max=40.0, n_pts=400):
    # ODEs for H(r), K(r) in standard hedgehog:
    #   H'' + (2/r) H' - (2 K^2 / r^2) H - (beta^2 / 2) (H^2 - 1) H = 0
    #   K'' - (K^2 - 1) K / r^2 - H^2 K = 0
    # Check V(H) = (beta^2 / 8) (H^2 - 1)^2 => dV/dH = (beta^2 / 2) (H^2 - 1) H. Exact!
    r_min = 1e-3
    r = np.geomspace(r_min, r_max, n_pts)

    def ode(x, y):
        H, Hp, K, Kp = y
        Hpp = -(2.0 / x) * Hp + (2.0 * K**2 / x**2) * H + 0.5 * beta**2 * (H**2 - 1.0) * H
        Kpp = (K**2 - 1.0) * K / x**2 + H**2 * K
        return np.vstack([Hp, Hpp, Kp, Kpp])

    def bc(ya, yb):
        # At r_min: H(r) ~ c1 * r (H - r*H' = 0), K(r) ~ 1 - c2 * r^2 (K - 1 - 0.5*r*K' = 0)
        # At r_max: for beta=0, H ~ 1 - 1/r so exact Robin BC is H + r*H' = 1!
        bc_H_out = (yb[0] + r_max * yb[1] - 1.0) if beta == 0.0 else (yb[0] - 1.0)
        return np.array([
            ya[0] - r_min * ya[1],
            ya[2] - 1.0 - 0.5 * r_min * ya[3],
            bc_H_out,
            yb[2],
        ])

    if beta > 2.0:
        H0 = np.tanh(0.6 * beta * r)
    else:
        H0 = np.where(r < 1e-2, r / 3.0, 1.0 / np.tanh(r) - 1.0 / r)
    Hp0 = np.gradient(H0, r)
    K0 = np.where(r < 1e-2, 1.0 - r**2 / 6.0, r / np.sinh(np.minimum(r, 50.0)))
    Kp0 = np.gradient(K0, r)
    sol = solve_bvp(ode, bc, r, np.vstack([H0, Hp0, K0, Kp0]), tol=1e-8 if beta >= 4.0 else 1e-9, max_nodes=60000)
    if not sol.success:
        raise RuntimeError(f"solve_bvp failed for beta={beta}: {sol.message}")

    # Integrate energy on dense log-grid from 0 to r_max, plus exact Coulomb tail 4*pi*(0.5/r_max)
    rg = np.geomspace(r_min, r_max, 4000)
    H, Hp, K, Kp = sol.sol(rg)
    # Energy density times 4*pi*r^2:
    # 0.5*(B_i^a)^2 = Kp^2 / r^2 + (K^2 - 1)^2 / (2 r^4)
    # 0.5*(D_i phi^a)^2 = 0.5*Hp^2 + (K*H/r)^2
    # V = (beta^2 / 8) * (H^2 - 1)^2
    integrand = 4.0 * np.pi * (
        Kp**2 + (K**2 - 1.0)**2 / (2.0 * rg**2)
        + 0.5 * rg**2 * Hp**2 + (K * H)**2
        + (beta**2 / 8.0) * rg**2 * (H**2 - 1.0)**2
    )
    E_num = np.trapezoid(integrand, rg)
    # Analytic small-r contribution r < r_min is O(r_min^3) ~ 1e-12
    # Analytic tail r > r_max:
    # For beta > 0: H -> 1 exponentially, K -> 0 exponentially => pure magnetic tail 4*pi * 1/(2 r_max) = 2*pi/r_max
    # For beta = 0: H -> 1 - 1/r => 0.5*r^2*Hp^2 = 0.5/r^2 too => tail = 4*pi/r_max!
    E_tail = (4.0 * np.pi / r_max) if beta == 0.0 else (2.0 * np.pi / r_max)
    E_tot = E_num + E_tail
    B1 = E_tot / (4.0 * np.pi)
    # Also check Bogomolny identity at beta=0
    return {
        "beta": float(beta),
        "B1": float(B1),
        "E_tot": float(E_tot),
        "E_tail": float(E_tail),
        "r_max": float(r_max),
        "n_nodes": int(sol.x.size),
        "H_rmax_err": float(abs(H[-1] - 1.0)),
        "K_rmax": float(abs(K[-1])),
    }


def solve_charge2_r3(beta, R_max=30.0, Nr=96, Nth=48, maxiter=1500):
    """Exact axisymmetric charge-n=2 monopole on R^3 in polar (r, theta) coordinates!
    Wait: use spherical-like stretched radial grid u = r / (r + s) on [0, 1] and theta in [0, pi/2].
    Standard winding-m=2 ansatz (Manton-Rebbi / Kleihaus-Kunz):
      Phi = phi_1 e_1 + phi_2 e_{rho,m}
      A_r = A_r e_{phi,m}, A_theta = A_th e_{phi,m}, A_phi = (a_1 - m) e_1 + a_2 e_{rho,m}
    Wait: for m=2, |F_{r,phi}|^2/(2 r^2 sin^2 th) has D_s a = d_s a - A_s x a, and D_phi Phi = (a_1 phi_2 - a_2 phi_1) e_{phi,m}.
    Exact energy:
      E = 2*pi * 2 * int_0^{R_max} dr int_0^{pi/2} dth [
          0.5 * sin(th) * (d_r A_th - d_th A_r)^2
        + 0.5 / sin(th) * ( |D_r a|^2 + |D_th a|^2 / r^2 )
        + 0.5 * r^2 sin(th) * ( |D_r p|^2 + |D_th p|^2 / r^2 )
        + 0.5 / sin(th) * (a_1 p_2 - a_2 p_1)^2
        + r^2 sin(th) * (beta^2 / 8) * (|p|^2 - 1)^2
      ]
    Wait: check m=1 against solve_isolated_b1 first to verify 100%!
    """
    return _solve_axisym_r3(m=2, beta=beta, R_max=R_max, Nr=Nr, Nth=Nth, maxiter=maxiter)


def _solve_axisym_r3(m, beta, R_max=30.0, Nr=96, Nth=48, maxiter=1500):
    # Use log-like radial coordinate: r = s * tan(x) or r = exp(u) - r0? Simple r = s * u / (1 - u) capped at R_max!
    s = 2.0
    u_max = R_max / (R_max + s)
    u = np.linspace(0.0, u_max, Nr)
    th = np.linspace(0.0, 0.5 * np.pi, Nth)
    du = u[1] - u[0]
    dth = th[1] - th[0]
    r = s * u / (1.0 - u)
    # Use lattice links in (u, th) coordinates so gauge invariance is exact!
    # dr/du = s / (1 - u)^2
    rc = 0.5 * (r[:-1] + r[1:])[:, None]
    dr = np.diff(r)[:, None]
    thc = 0.5 * (th[:-1] + th[1:])[None, :]
    r_n = r[:, None]
    th_n = th[None, :]
    sin_c = np.sin(thc)
    sin_n = np.sin(th_n)

    ww = np.ones((1, Nth)); ww[0, 0] = 0.5; ww[0, -1] = 0.5
    wr = np.ones((Nr, 1)); wr[0, 0] = 0.5; wr[-1, 0] = 0.5

    # Initial guess: exact radial profile with winding m!
    # For m=2: phi_1 = H cos(th), phi_2 = H sin(th); a_1 = m*(1 - (1-K)*sin^2 th)?
    # Check at th=0 (axis): a_1 = m, a_2 = 0 (so A_phi = 0!). At th=pi/2 (equator): a_1 = 0, a_2 = 0 for BPS m=1;
    # for m=2, a_1 = m cos^2 th + m K sin^2 th -> 0 at th=pi/2, inf.
    # For m=2, A_th = -(1 - K) (with sign matching s=-1 convention: check m=1: A_r=0, A_th=-(1-K)!)
    RR, TT = np.meshgrid(r, th, indexing='ij')
    xi = RR / np.sqrt(float(m))
    xs = np.maximum(xi, 1e-4)
    H = np.where(xi < 1e-4, xi / 3.0, 1.0 / np.tanh(xs) - 1.0 / xs)
    K = np.where(xi < 1e-4, 1.0 - xi**2 / 6.0, xs / np.sinh(np.minimum(xs, 50.0)))
    # Smooth radial-angle dependence: for m=2, at th=0 phi_2 ~ sin^2(th)!
    # Better: use pure gauge-regularized initial guess from Kleihaus-Kunz:
    # phi = H * (cos(th), sin(th)) works near r -> inf; near r -> 0, p2 ~ r^m sin^m(th)!
    f_m = np.tanh((RR / 2.0)**(m - 1)) if m > 1 else 1.0
    p1 = H * np.cos(TT)
    p2 = H * np.sin(TT) * (f_m if m == 1 else np.sin(TT)**(m - 1) * (1.0 - np.exp(-RR)) + np.exp(-RR) * np.sin(TT)**(m - 1))
    # Normalize direction smoothly for r > 2
    if m > 1:
        # Clean initial guess in polar gauge (r, th):
        # F_rth = d_r A_th - d_th A_r; for m=1 hedgehog, A_r = 0, A_th = -(1-K) (since A_th = r * A_theta_hat = -(1-K) e_phi)!
        # Check m=1: D_th p = d_th p + A_th (p2, -p1)? Wait: d_th(cos th, sin th) = (-sin th, cos th);
        # with s=-1 convention D_th p = (d_th p1 + A_th p2, d_th p2 - A_th p1) = (-(1-A_th)sin, (1-A_th)cos) = K (-sin, cos)!
        # YES! A_th = +(1-K) in s=-1 convention!
        p1 = H * np.cos(TT)
        p2 = H * np.sin(TT)
        a1 = m * (np.cos(TT)**2 + K * np.sin(TT)**2)
        a2 = m * (1.0 - K) * np.sin(TT) * np.cos(TT)
        # Note for m=2 at r=0: a1=m, a2=0; at r=inf: a1=m cos^2 th, a2=m sin th cos th => a = m cos(th) * hat_phi!
        # Check flux on S^2: m * int_0^{pi/2} 2*pi * 0.5 * (-d_th(m cos th))?
        # Wait: A_phi = (a1 - m) e_1 + a2 e_rho => hat_phi . a = m cos(th). Flux = 2 * 2*pi * 0.5 * [m cos(0) - m cos(pi/2)] = 2*pi*m! EXACT!
        Ar = np.zeros_like(RR)
        Ath = -(1.0 - K) * np.ones_like(RR)
        # Check s=-1 link convention: tt = -Ath*dth => R(-Ath*dth)(p1, p2) = (p1 + Ath*dth*p2, p2 - Ath*dth*p1)
        # => dp/dth - (Ath*p2, -Ath*p1) = (d_th p1 - Ath p2, d_th p2 + Ath p1)
        # For p = (cos th, sin th): d_th p = (-sin th, cos th), so Ath = -1 cancels d_th p identically!
        p1 = H * np.cos(TT) * (1.0 - np.exp(-(RR / 1.5)**2)) if m == 2 else H * np.cos(TT)
        p2 = H * np.sin(TT)**2 * (1.0 - np.exp(-(RR / 1.5)**2)) if m == 2 else H * np.sin(TT)
        pm = np.hypot(p1, p2)
        p1 = np.where(pm > 1e-10, H * p1 / np.maximum(pm, 1e-10), 0.0)
        p2 = np.where(pm > 1e-10, H * p2 / np.maximum(pm, 1e-10), 0.0)
    else:
        p1 = H * np.cos(TT)
        p2 = H * np.sin(TT)
        a1 = np.cos(TT)**2 + K * np.sin(TT)**2
        a2 = (1.0 - K) * np.sin(TT) * np.cos(TT)
        Ar = np.zeros_like(RR)
        Ath = -(1.0 - K)

    # Precompute weights (factor 2*pi*2*0.5 = 2*pi)
    # r-links (Nr-1, Nth): dr * dth * sin_n * ww
    W_pr = 2.0 * np.pi * (rc**2) * dr * dth * sin_n * ww
    W_ar = 2.0 * np.pi * np.where(sin_n > 0, dr * dth / np.maximum(sin_n, 1e-30), 0.0) * ww
    # th-links (Nr, Nth-1):
    # Wait: use trapezoidal radial measure r_n * dr_trap; let dr_t be node-centered dr!
    dr_t = np.zeros((Nr, 1))
    dr_t[0, 0] = 0.5 * (r[1] - r[0])
    dr_t[1:-1, 0] = 0.5 * (r[2:] - r[:-2])
    dr_t[-1, 0] = 0.5 * (r[-1] - r[-2])
    W_pt = 2.0 * np.pi * dr_t * dth * sin_c
    W_at = 2.0 * np.pi * np.where(r_n > 0, dr_t * dth / np.maximum(r_n**2 * sin_c, 1e-30), 0.0)
    # plaquette (Nr-1, Nth-1):
    W_pl = 2.0 * np.pi * (dr * dth * sin_c)
    # node (Nr, Nth):
    W_c = 2.0 * np.pi * np.where(sin_n > 0, dr_t * dth * ww / np.maximum(sin_n, 1e-30), 0.0)
    W_v = 2.0 * np.pi * (r_n**2 * dr_t * dth * sin_n * ww)

    def apply_bc(p1, p2, a1, a2, Ar, Ath):
        # r = 0 (i=0)
        p1[0, :] = 0.0; p2[0, :] = 0.0
        a1[0, :] = float(m); a2[0, :] = 0.0
        Ar[0, :] = 0.0; Ath[0, :] = 0.0
        # th = 0 (j=0, symmetry axis)
        p2[:, 0] = 0.0; p1[:, 0] = p1[:, 1]
        a1[:, 0] = float(m); a2[:, 0] = 0.0
        Ar[:, 0] = 0.0; Ath[:, 0] = Ath[:, 1]
        # th = pi/2 (j=-1, equatorial plane):
        p1[:, -1] = 0.0; p2[:, -1] = p2[:, -2]
        a1[:, -1] = a1[:, -2]; a2[:, -1] = 0.0
        Ar[:, -1] = 0.0; Ath[:, -1] = Ath[:, -2]
        # r = R_max (i=-1)
        p1[-1, :] = np.cos(th); p2[-1, :] = np.sin(th)
        a1[-1, :] = m * np.cos(th)**2; a2[-1, :] = m * np.sin(th) * np.cos(th)
        Ar[-1, :] = 0.0; Ath[-1, :] = 1.0
        # For m=2 at th=0, Ath=1! Wait: for m=2, at th=0, phi=(p1, 0), a=(2,0), so Ath=0?
        # Check exact asymptotic A_th at r->inf for m=2:
        #   D_th phi = d_th(cos th, sin th) + Ath (sin th, -cos th) = (-(1-Ath)sin th, (1-Ath)cos th) = 0 => Ath = 1 EVERYWHERE at r->inf!
        #   Check D_th a for m=2: d_th(2 cos^2, 2 sin cos) + Ath (2 sin cos, -2 cos^2) = 2(-2sin cos + sin cos, cos^2-sin^2-cos^2) = 2(-sin cos, -sin^2) = -2 sin (cos, sin) = -2 sin hat_phi!
        #   So B_r = (1/(r^2 sin th)) |D_th a| = 2/r^2! Flux = 4*pi*r^2 * 2/r^2 = 8*pi -> Wait: 2*pi*2 = 4*pi? (g_{5,A}=1/2 => flux = 2*pi*m / (1/2) = 4*pi*m!)
        #   EXACT!! For m=2, B_r = 2/r^2, and D_th phi = 0 requires Ath -> 1!

    def energy_and_grad(p1, p2, a1, a2, Ar, Ath):
        # Link angles: s=-1 => tr = -Ar*dr, tt = -Ath*dth
        tr = -Ar[:-1, :] * dr
        ct, st = np.cos(tr), np.sin(tr)
        rp1 = p1[:-1, :]*ct - p2[:-1, :]*st; rp2 = p1[:-1, :]*st + p2[:-1, :]*ct
        dp1r = (p1[1:, :] - rp1) / dr; dp2r = (p2[1:, :] - rp2) / dr
        ra1 = a1[:-1, :]*ct - a2[:-1, :]*st; ra2 = a1[:-1, :]*st + a2[:-1, :]*ct
        da1r = (a1[1:, :] - ra1) / dr; da2r = (a2[1:, :] - ra2) / dr

        tt = -Ath[:, :-1] * dth
        cw, sw = np.cos(tt), np.sin(tt)
        wp1 = p1[:, :-1]*cw - p2[:, :-1]*sw; wp2 = p1[:, :-1]*sw + p2[:, :-1]*cw
        dp1t = (p1[:, 1:] - wp1) / dth; dp2t = (p2[:, 1:] - wp2) / dth
        wa1 = a1[:, :-1]*cw - a2[:, :-1]*sw; wa2 = a1[:, :-1]*sw + a2[:, :-1]*cw
        da1t = (a1[:, 1:] - wa1) / dth; da2t = (a2[:, 1:] - wa2) / dth

        # Plaquette F_rth = (Ath(i+1,j) - Ath(i,j))/dr - (Ar(i,j+1) - Ar(i,j))/dth
        Frt = (Ath[1:, :-1] - Ath[:-1, :-1]) / dr - (Ar[:-1, 1:] - Ar[:-1, :-1]) / dth
        cr = a1 * p2 - a2 * p1
        p2m1 = p1**2 + p2**2 - 1.0

        E = (np.sum(W_pr * (dp1r**2 + dp2r**2))
             + np.sum(W_ar * (da1r**2 + da2r**2))
             + np.sum(W_pt * (dp1t**2 + dp2t**2))
             + np.sum(W_at * (da1t**2 + da2t**2))
             + np.sum(W_pl * Frt**2)
             + np.sum(W_c * cr**2)
             + np.sum(W_v * (0.25 * beta**2) * p2m1**2))

        gp1 = np.zeros_like(p1); gp2 = np.zeros_like(p2)
        ga1 = np.zeros_like(a1); ga2 = np.zeros_like(a2)
        gAr = np.zeros_like(Ar); gAth = np.zeros_like(Ath)

        c = 2.0 * W_pr / dr
        gp1[1:, :] += c * dp1r; gp2[1:, :] += c * dp2r
        gp1[:-1, :] -= c * (dp1r*ct + dp2r*st)
        gp2[:-1, :] -= c * (-dp1r*st + dp2r*ct)
        gAr[:-1, :] += 2.0 * W_pr * (-dp1r * rp2 + dp2r * rp1)

        c = 2.0 * W_ar / dr
        ga1[1:, :] += c * da1r; ga2[1:, :] += c * da2r
        ga1[:-1, :] -= c * (da1r*ct + da2r*st)
        ga2[:-1, :] -= c * (-da1r*st + da2r*ct)
        gAr[:-1, :] += 2.0 * W_ar * (-da1r * ra2 + da2r * ra1)

        c = 2.0 * W_pt / dth
        gp1[:, 1:] += c * dp1t; gp2[:, 1:] += c * dp2t
        gp1[:, :-1] -= c * (dp1t*cw + dp2t*sw)
        gp2[:, :-1] -= c * (-dp1t*sw + dp2t*cw)
        gAth[:, :-1] += 2.0 * W_pt * (-dp1t * wp2 + dp2t * wp1)

        c = 2.0 * W_at / dth
        ga1[:, 1:] += c * da1t; ga2[:, 1:] += c * da2t
        ga1[:, :-1] -= c * (da1t*cw + da2t*sw)
        ga2[:, :-1] -= c * (-da1t*sw + da2t*cw)
        gAth[:, :-1] += 2.0 * W_at * (-da1t * wa2 + da2t * wa1)

        cf = 2.0 * W_pl * Frt
        gAth[1:, :-1] += cf / dr; gAth[:-1, :-1] -= cf / dr
        gAr[:-1, 1:] -= cf / dth; gAr[:-1, :-1] += cf / dth

        cc = 2.0 * W_c * cr
        gp2 += cc * a1; gp1 -= cc * a2
        ga1 += cc * p2; ga2 -= cc * p1
        cv = W_v * (beta**2) * p2m1
        gp1 += cv * p1; gp2 += cv * p2
        return E, (gp1, gp2, ga1, ga2, gAr, gAth)

    # Fix Ath[:, 0] boundary carefully: for m=2, at th=0, a1=m, a2=0, p2=0 -> D_th a1 = 0, D_th p2 = p1 * Ath!
    # Wait: for m=1, d_th p2 ~ p1, so Ath=1 cancels! For m=2, p2 ~ sin^2(th), so d_th p2 = 0 at th=0, AND
    # W_pt has sin_c > 0! Let's check: at j=0, a1=m, a2=0, D_th p2 = p2[:,1]/dth - Ath[:,0]*p1[:,0] ->
    # At r=inf, p2 = sin(th), so Ath -> 1! Oh, because near the axis the m=2 monopole has a regular solution where
    # Ath[:, 0] = 0? No! For m=2 in Manton-Rebbi polar gauge, Phi = H (cos, sin), which has winding 2 around phi,
    # and the axis behavior is a1 ~ 2 - c r^2 sin^2 th, p2 ~ c' r^2 sin^2 th (Wait: then D_th a1 / sin th -> 0 requires Ath(0)=0?
    # Let's check: in R^3, m=2 has D_th phi = d_th(cos, sin) + Ath(sin, -cos), so if phi -> (cos th, sin th), Ath -> 1 everywhere at r->inf;
    # at th=0, p1=1, p2=0, d_th p2 = 0 => Ath = 0 at th=0 for small r, and transitions to 1 at r->inf! So leave Ath[:,0] FREE or Neumann!)
    # Better: use Neumann on Ath[:,0] (since W_at has 1/sin_c, let's check m=2 energy at beta=0 -> MUST give 2.000!)
    shape = p1.shape
    def pack(vs): return np.concatenate([v.ravel() for v in vs])
    def unpack(x):
        n = shape[0] * shape[1]
        return tuple(x[k * n:(k + 1) * n].reshape(shape) for k in range(6))

    # NOTE: for m=2, check if (1-K) at th=0 works: keep Ath[:,0] FREE (just drop Ath[:,0]=Ath[:,1] if m>1)
    def apply_bc_m(p1, p2, a1, a2, Ar, Ath):
        p1[0, :] = 0.0; p2[0, :] = 0.0
        a1[0, :] = float(m); a2[0, :] = 0.0
        Ar[0, :] = 0.0; Ath[0, :] = 0.0
        p2[:, 0] = 0.0; p1[:, 0] = p1[:, 1]
        a1[:, 0] = float(m); a2[:, 0] = 0.0
        Ar[:, 0] = 0.0
        if m == 1:
            Ath[:, 0] = Ath[:, 1]
        p1[:, -1] = 0.0; p2[:, -1] = p2[:, -2]
        a1[:, -1] = a1[:, -2]; a2[:, -1] = 0.0
        Ar[:, -1] = 0.0; Ath[:, -1] = Ath[:, -2]
        p1[-1, :] = np.cos(th); p2[-1, :] = np.sin(th)
        a1[-1, :] = m * np.cos(th)**2; a2[-1, :] = m * np.sin(th) * np.cos(th)
        Ar[-1, :] = 0.0; Ath[-1, :] = -1.0

    def obj(x):
        vs = list(unpack(x))
        apply_bc_m(*vs)
        E, gs = energy_and_grad(*vs)
        gp1, gp2, ga1, ga2, gAr, gAth = [g.copy() for g in gs]
        for g in (gp1, gp2, ga1, ga2, gAr, gAth):
            g[0, :] = 0.0; g[-1, :] = 0.0
        gp1[:, 1] += gp1[:, 0]; gp1[:, 0] = 0.0; gp2[:, 0] = 0.0
        ga1[:, 0] = 0.0; ga2[:, 0] = 0.0; gAr[:, 0] = 0.0
        if m == 1:
            gAth[:, 1] += gAth[:, 0]; gAth[:, 0] = 0.0
        gp2[:, -2] += gp2[:, -1]; gp2[:, -1] = 0.0; gp1[:, -1] = 0.0
        ga1[:, -2] += ga1[:, -1]; ga1[:, -1] = 0.0; ga2[:, -1] = 0.0
        gAr[:, -1] = 0.0; gAth[:, -2] += gAth[:, -1]; gAth[:, -1] = 0.0
        return E, pack((gp1, gp2, ga1, ga2, gAr, gAth))

    apply_bc_m(p1, p2, a1, a2, Ar, Ath)
    # Wait: for m=2, at th=0 and r=inf, what is the exact asymptotic energy of m=2?
    # Note B_r = m / r^2 => magnetic tail r > R_max is 4*pi * m^2 / (2 R_max)!
    # For beta=0, Bogomolny bound requires |D Phi| = |B| => tail = 4*pi * m^2 / R_max!
    res = minimize(obj, pack((p1, p2, a1, a2, Ar, Ath)), method='L-BFGS-B', jac=True,
                   options={'maxiter': maxiter, 'ftol': 1e-13, 'gtol': 1e-7})
    E_tail = (4.0 * np.pi * m**2 / R_max) if beta == 0.0 else (2.0 * np.pi * m**2 / R_max)
    return float((res.fun + E_tail) / (4.0 * np.pi)), int(res.nit), float(res.fun)


if __name__ == "__main__":
    DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    os.makedirs(DATA, exist_ok=True)
    betas = [0.0, 0.1, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0]
    print("=== 1D Isolated R^3 Monopole B_1(beta) ===")
    b1_rows = []
    for b in betas:
        row = solve_isolated_b1(b, r_max=60.0 if b == 0.0 else 40.0)
        b1_rows.append(row)
        print(f"  beta={b:4.2f}: B1={row['B1']:.10f}  (nodes={row['n_nodes']}, K_rmax={row['K_rmax']:.2e})")

    print("\n=== Cross-check 2D R^3 Polar Solver at m=1 vs 1D ODE ===")
    for b in [0.0, 1.0]:
        b1_2d, nit, En = _solve_axisym_r3(1, b, R_max=30.0, Nr=96, Nth=48)
        b1_1d = [r['B1'] for r in b1_rows if r['beta'] == b][0]
        print(f"  m=1, beta={b}: 2D B1={b1_2d:.6f} vs 1D B1={b1_1d:.6f} (diff={b1_2d-b1_1d:+.6f}, nit={nit})")

    print("\n=== 2D Axisymmetric Charge-2 Monopole B_2(beta) on R^3 ===")
    b2_rows = []
    for b in [0.0, 0.25, 0.5, 1.0, 2.0, 4.0]:
        b2, nit, En = solve_charge2_r3(b, R_max=30.0, Nr=96, Nth=48, maxiter=2000)
        b1_1d = [r['B1'] for r in b1_rows if r['beta'] == b][0]
        ratio = b2 / (2.0 * b1_1d)
        bar = 4.0 * np.pi * (0.5 * b2 - b1_1d)
        b2_rows.append({"beta": float(b), "B2": float(b2), "B1": float(b1_1d), "B2_over_2B1": float(ratio), "barrier_tilde_mu": float(bar), "nit": nit})
        print(f"  beta={b:4.2f}: B2={b2:.6f}, B2/(2B1)={ratio:.6f}, (B2/2 - B1)*4pi={bar:.6f} (nit={nit})")

    # Convergence check for B2 at beta=1.0
    print("\n=== B2 Convergence check (beta=1.0) ===")
    for (Rmax, Nr, Nth) in [(20.0, 64, 32), (30.0, 96, 48), (40.0, 128, 64)]:
        b2, nit, _ = solve_charge2_r3(1.0, R_max=Rmax, Nr=Nr, Nth=Nth, maxiter=2500)
        print(f"  Rmax={Rmax}, ({Nr},{Nth}): B2={b2:.6f} (nit={nit})")

    with open(os.path.join(DATA, "b_curves.json"), "w") as f:
        json.dump({"b1": b1_rows, "b2": b2_rows}, f, indent=2)
