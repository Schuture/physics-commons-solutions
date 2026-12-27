"""2D Axisymmetric non-BPS compactified 't Hooft-Polyakov monopole string solver.

Solves the full 5D SU(2) + adjoint Higgs static equations on R^2_{rho,phi} x S^1_w
(and S^1_w / Z_2 orbifold fixed-plane w=1 half-monopole + bulk w=2 string at w_0 in (0, ell/2])
using an exact U(1)-gauge-covariant 2D lattice energy functional with analytic gradient
and stretched radial grid rho(s) to simultaneously resolve the core (dr ~ 0.05-0.1 / m_W)
and the far-field axion tail (rho_IR >> L).

Dimensionless units: m_W = g_{5,2} v_5 = 1, v_5 = 1, g_{5,2} = 1, beta = m_rho / m_W.
Exact S^1 -> Dirac asymptotic prediction (for beta * L >> 1, rho_IR / L >> 1):
  tilde_mu_{S^1}(rho_IR; L, beta) = 4 pi B_1(beta) + (4 pi / L) * [ln(rho_IR / L) + gamma_E - ln 2]
Orbifold S^1/Z_2 exact quotient identities (interval length ell, f_orb^2 = 1 / (g_{5,2}^2 ell)):
  w=1 fixed-plane: tilde_mu_fp(rho_IR; ell) = 0.5 * tilde_mu_{S^1}(rho_IR; 2 ell)
  w=2 bulk (w0=ell/2): tilde_mu_bulk(rho_IR; ell) = tilde_mu_{S^1}(rho_IR; ell)
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize
from scipy.special import k0, k1, digamma


def make_stretched_rho(rho_IR, Nr, rho_core=3.0, frac_core=0.55):
    """Smooth C^1 stretched radial grid: fine near core, geometric up to rho_IR."""
    # Use smooth sinh mapping: rho(s) = a * sinh(c * s), s in [0, 1]
    # Choose c so that at s=frac_core, rho = rho_core, and at s=1, rho = rho_IR
    from scipy.optimize import brentq
    if rho_IR <= rho_core * 2.0:
        return np.linspace(0.0, rho_IR, Nr)
    def f(c):
        return np.sinh(c * frac_core) / np.sinh(c) - rho_core / rho_IR
    c = brentq(f, 1e-4, 20.0)
    s = np.linspace(0.0, 1.0, Nr)
    return rho_IR * np.sinh(c * s) / np.sinh(c)


def solve_s1_periodic(L, beta, rho_IR=None, Nr=160, Nw=64, maxiter=3000, gtol=1e-7,
                      save_profile=False):
    if rho_IR is None:
        rho_IR = max(3.5 * L, 24.0)
    rho = make_stretched_rho(rho_IR, Nr, rho_core=min(3.5, 0.4 * L), frac_core=0.5)
    w = np.linspace(0.0, 0.5 * L, Nw)
    dr = np.diff(rho)[:, None]             # (Nr-1, 1)
    dw = w[1] - w[0]
    rc = 0.5 * (rho[:-1] + rho[1:])[:, None]
    dr_t = np.zeros((Nr, 1))
    dr_t[0, 0] = 0.5 * dr[0, 0]
    dr_t[1:-1, 0] = 0.5 * (dr[:-1, 0] + dr[1:, 0])
    dr_t[-1, 0] = 0.5 * dr[-1, 0]

    R, W = np.meshgrid(rho, w, indexing='ij')
    r = np.sqrt(R**2 + W**2 + 1e-30)

    # Initial guess smoothly blending hedgehog near (0,0) into exact far-field
    H = np.where(r < 1e-4, r / 3.0, 1.0 / np.tanh(r) - 1.0 / r)
    K = np.where(r < 1e-4, 1.0 - r**2 / 6.0, r / np.sinh(np.minimum(r, 50.0)))
    th0 = np.arctan2(R, W)
    th_inf = 0.5 * np.pi * (1.0 - 2.0 * W / L)
    blend = 1.0 - np.exp(-(R / (0.35 * L))**2)
    th = (1.0 - blend) * th0 + blend * th_inf
    p1 = H * np.cos(th); p2 = H * np.sin(th)
    a1 = (1.0 - blend) * (1.0 - (1.0 - K) * np.sin(th0)**2) + blend * (2.0 * W / L) * np.cos(th_inf)
    a2 = (1.0 - blend) * ((1.0 - K) * np.sin(th0) * np.cos(th0)) + blend * (2.0 * W / L) * np.sin(th_inf)
    Aw = (1.0 - blend) * (R * (1.0 - K) / (r**2 + 1e-12)) + blend * (np.pi / L)
    Ar = (1.0 - blend) * (-W * (1.0 - K) / (r**2 + 1e-12))

    # Weights (factor 2 for [-L/2, L/2] * 2*pi for phi * 0.5 for 1/2|.|^2 = 2*pi)
    ww = np.ones((1, Nw)); ww[0, 0] = 0.5; ww[0, -1] = 0.5
    rho_n = rho[:, None]
    W_r = 2.0 * np.pi * rc * dr * dw * ww
    W_ar = W_r / (rc**2)
    W_w = 2.0 * np.pi * rho_n * dr_t * dw
    W_aw = np.where(rho_n > 0, W_w / np.maximum(rho_n**2, 1e-30), 0.0)
    W_pl = 2.0 * np.pi * rc * dr * dw
    W_n = 2.0 * np.pi * rho_n * dr_t * dw * ww
    W_c = np.where(rho_n > 0, W_n / np.maximum(rho_n**2, 1e-30), 0.0)

    th_e = 0.5 * np.pi * (1.0 - 2.0 * w / L)

    def apply_bc(p1, p2, a1, a2, Aw, Ar):
        p2[0, :] = 0.0; p1[0, :] = p1[1, :]
        a1[0, :] = 1.0; a2[0, :] = 0.0
        Aw[0, :] = 0.0; Ar[0, :] = 0.0
        p1[:, 0] = 0.0; p2[:, 0] = p2[:, 1]
        a1[:, 0] = a1[:, 1]; a2[:, 0] = 0.0
        Aw[:, 0] = Aw[:, 1]; Ar[:, 0] = 0.0
        p2[:, -1] = 0.0; p1[:, -1] = p1[:, -2]
        a1[:, -1] = 1.0; a2[:, -1] = 0.0
        Aw[:, -1] = Aw[:, -2]; Ar[:, -1] = 0.0
        p1[-1, :] = np.cos(th_e); p2[-1, :] = np.sin(th_e)
        a1[-1, :] = (2.0 * w / L) * np.cos(th_e)
        a2[-1, :] = (2.0 * w / L) * np.sin(th_e)
        Aw[-1, :] = np.pi / L; Ar[-1, :] = 0.0
        p1[0, 0] = 0.0; p2[0, 0] = 0.0
        a1[0, 0] = 1.0; a2[0, 0] = 0.0
        Aw[0, 0] = 0.0; Ar[0, 0] = 0.0

    def energy_and_grad(p1, p2, a1, a2, Aw, Ar):
        tr = -Ar[:-1, :] * dr
        ct, st = np.cos(tr), np.sin(tr)
        rp1 = p1[:-1, :]*ct - p2[:-1, :]*st; rp2 = p1[:-1, :]*st + p2[:-1, :]*ct
        dp1r = (p1[1:, :] - rp1) / dr; dp2r = (p2[1:, :] - rp2) / dr
        ra1 = a1[:-1, :]*ct - a2[:-1, :]*st; ra2 = a1[:-1, :]*st + a2[:-1, :]*ct
        da1r = (a1[1:, :] - ra1) / dr; da2r = (a2[1:, :] - ra2) / dr

        tw = -Aw[:, :-1] * dw
        cw, sw = np.cos(tw), np.sin(tw)
        wp1 = p1[:, :-1]*cw - p2[:, :-1]*sw; wp2 = p1[:, :-1]*sw + p2[:, :-1]*cw
        dp1w = (p1[:, 1:] - wp1) / dw; dp2w = (p2[:, 1:] - wp2) / dw
        wa1 = a1[:, :-1]*cw - a2[:, :-1]*sw; wa2 = a1[:, :-1]*sw + a2[:, :-1]*cw
        da1w = (a1[:, 1:] - wa1) / dw; da2w = (a2[:, 1:] - wa2) / dw

        Fwr = (Ar[:-1, 1:] - Ar[:-1, :-1]) / dw - (Aw[1:, :-1] - Aw[:-1, :-1]) / dr
        cr = a1 * p2 - a2 * p1
        p2m1 = p1**2 + p2**2 - 1.0

        E = (np.sum(W_r * (dp1r**2 + dp2r**2))
             + np.sum(W_ar * (da1r**2 + da2r**2))
             + np.sum(W_w * (dp1w**2 + dp2w**2))
             + np.sum(W_aw * (da1w**2 + da2w**2))
             + np.sum(W_pl * Fwr**2)
             + np.sum(W_c * cr**2)
             + np.sum(W_n * (0.25 * beta**2) * p2m1**2))

        gp1 = np.zeros_like(p1); gp2 = np.zeros_like(p2)
        ga1 = np.zeros_like(a1); ga2 = np.zeros_like(a2)
        gAw = np.zeros_like(Aw); gAr = np.zeros_like(Ar)

        c = 2.0 * W_r / dr
        gp1[1:, :] += c * dp1r; gp2[1:, :] += c * dp2r
        gp1[:-1, :] -= c * (dp1r*ct + dp2r*st)
        gp2[:-1, :] -= c * (-dp1r*st + dp2r*ct)
        gAr[:-1, :] += 2.0 * W_r * (-dp1r * rp2 + dp2r * rp1)

        c = 2.0 * W_ar / dr
        ga1[1:, :] += c * da1r; ga2[1:, :] += c * da2r
        ga1[:-1, :] -= c * (da1r*ct + da2r*st)
        ga2[:-1, :] -= c * (-da1r*st + da2r*ct)
        gAr[:-1, :] += 2.0 * W_ar * (-da1r * ra2 + da2r * ra1)

        c = 2.0 * W_w / dw
        gp1[:, 1:] += c * dp1w; gp2[:, 1:] += c * dp2w
        gp1[:, :-1] -= c * (dp1w*cw + dp2w*sw)
        gp2[:, :-1] -= c * (-dp1w*sw + dp2w*cw)
        gAw[:, :-1] += 2.0 * W_w * (-dp1w * wp2 + dp2w * wp1)

        c = 2.0 * W_aw / dw
        ga1[:, 1:] += c * da1w; ga2[:, 1:] += c * da2w
        ga1[:, :-1] -= c * (da1w*cw + da2w*sw)
        ga2[:, :-1] -= c * (-da1w*sw + da2w*cw)
        gAw[:, :-1] += 2.0 * W_aw * (-da1w * wa2 + da2w * wa1)

        cf = 2.0 * W_pl * Fwr
        gAr[:-1, 1:] += cf / dw; gAr[:-1, :-1] -= cf / dw
        gAw[1:, :-1] -= cf / dr; gAw[:-1, :-1] += cf / dr

        cc = 2.0 * W_c * cr
        gp2 += cc * a1; gp1 -= cc * a2
        ga1 += cc * p2; ga2 -= cc * p1
        cv = W_n * (beta**2) * p2m1
        gp1 += cv * p1; gp2 += cv * p2
        return E, (gp1, gp2, ga1, ga2, gAw, gAr)

    shape = (Nr, Nw)
    n_sz = Nr * Nw
    def pack(vs): return np.concatenate([v.ravel() for v in vs])
    def unpack(x): return tuple(x[k*n_sz:(k+1)*n_sz].reshape(shape) for k in range(6))

    def obj(x):
        vs = list(unpack(x))
        apply_bc(*vs)
        E, gs = energy_and_grad(*vs)
        gp1, gp2, ga1, ga2, gAw, gAr = [g.copy() for g in gs]
        gp1[1, :] += gp1[0, :]; gp1[0, :] = 0.0; gp2[0, :] = 0.0
        ga1[0, :] = 0.0; ga2[0, :] = 0.0; gAw[0, :] = 0.0; gAr[0, :] = 0.0
        gp2[:, 1] += gp2[:, 0]; gp2[:, 0] = 0.0; gp1[:, 0] = 0.0
        ga1[:, 1] += ga1[:, 0]; ga1[:, 0] = 0.0; ga2[:, 0] = 0.0
        gAw[:, 1] += gAw[:, 0]; gAw[:, 0] = 0.0; gAr[:, 0] = 0.0
        gp1[:, -2] += gp1[:, -1]; gp1[:, -1] = 0.0; gp2[:, -1] = 0.0
        ga1[:, -1] = 0.0; ga2[:, -1] = 0.0
        gAw[:, -2] += gAw[:, -1]; gAw[:, -1] = 0.0; gAr[:, -1] = 0.0
        for g in (gp1, gp2, ga1, ga2, gAw, gAr):
            g[-1, :] = 0.0
        return E, pack((gp1, gp2, ga1, ga2, gAw, gAr))

    apply_bc(p1, p2, a1, a2, Aw, Ar)
    res = minimize(obj, pack((p1, p2, a1, a2, Aw, Ar)), method='L-BFGS-B', jac=True,
                   options={'maxiter': maxiter, 'ftol': 1e-14, 'gtol': gtol})
    p1, p2, a1, a2, Aw, Ar = unpack(res.x)
    apply_bc(p1, p2, a1, a2, Aw, Ar)

    # Extract radial magnetic field B_rho(rho, w) along w=0 and w=L/2 in units of g_{5,2} = 1
    # Note B_rho^3 = (1/rho) * hat_phi . D_w alpha
    tw = -Aw[:, :-1] * dw
    cw, sw = np.cos(tw), np.sin(tw)
    wa1 = a1[:, :-1]*cw - a2[:, :-1]*sw; wa2 = a1[:, :-1]*sw + a2[:, :-1]*cw
    da1w = (a1[:, 1:] - wa1) / dw; da2w = (a2[:, 1:] - wa2) / dw
    pm = np.maximum(np.hypot(p1[:, 1:], p2[:, 1:]), 1e-30)
    h1, h2 = p1[:, 1:] / pm, p2[:, 1:] / pm
    B_rho = np.where(rho_n > 0, (h1 * da1w + h2 * da2w) / np.maximum(rho_n, 1e-30), 0.0)

    out = {
        "L": float(L),
        "beta": float(beta),
        "rho_IR": float(rho_IR),
        "Nr": int(Nr),
        "Nw": int(Nw),
        "dr_min": float(dr[0, 0]),
        "dr_max": float(dr[-1, 0]),
        "dw": float(dw),
        "E_tot": float(res.fun),
        "nit": int(res.nit),
        "success": bool(res.success),
        "grad_inf": float(np.max(np.abs(res.jac))),
        "phi_mid_axis": float(np.hypot(p1[0, -1], p2[0, -1])),
    }
    if save_profile:
        # Subsample ~60 radii for crossover plot/table comparing with Dirac Poisson sum
        idx = np.unique(np.linspace(1, Nr - 2, 60).astype(int))
        wc = 0.5 * (w[:-1] + w[1:])
        prof = []
        for ii in idx:
            rr = float(rho[ii])
            # Exact Dirac chain B_rho (g_{5,2}=1 => g_{5,A}=1/2 => factor 2 over g_{5,A}=1!)
            br0 = float(B_rho[ii, 0])
            brm = float(B_rho[ii, -1])
            def dirac_br(rv, wv):
                val = 2.0 / (L * rv)
                for m in range(1, 150):
                    q = 2.0 * np.pi * m / L
                    arg = q * rv
                    if arg > 50: break
                    val += (4.0 / L) * q * k1(arg) * np.cos(q * wv)
                return float(val)
            prof.append({
                "rho": rr,
                "B_rho_w0": br0,
                "B_rho_wmid": brm,
                "B_dirac_w0": dirac_br(rr, float(wc[0])),
                "B_dirac_wmid": dirac_br(rr, float(wc[-1])),
                "B_r2": float(1.0 / (rr**2)),
                "B_axion": float(2.0 / (L * rr)),
                "phi_w0": float(np.hypot(p1[ii, 0], p2[ii, 0])),
                "phi_wmid": float(np.hypot(p1[ii, -1], p2[ii, -1])),
            })
        out["profile"] = prof
    return out


def solve_orbifold_w2_position(ell, w0, beta, rho_IR=None, Nr=120, Nw=80, maxiter=2500):
    """Exact 2D axisymmetric w=2 bulk monopole on S^1/Z_2 interval w in [0, ell],
    with the monopole zero pinned at (rho=0, w=w0), 0 < w0 <= ell/2.

    Covering circle has length 2*ell with monopoles at +w0 and -w0.
    Boundary conditions in smooth chart on [0, rho_IR] x [0, ell]:
      - w = 0 (fixed plane, mirror of +w0 at -w0):
          phi_1 = 0, d_w phi_2 = 0, d_w a_1 = 0, a_2 = 0, d_w A_w = 0, A_r = 0.
          Wait! At (rho=0, w=0), phi_1 = 0, phi_2 = 0, so a_1 is FREE (Wait: no, smooth axis at rho=0 has A_phi = 0 => a_1 = 1, a_2 = 0!).
          CHECK parity at w=0: monopole at +w0 has phi_1 ~ (w - w0) < 0 at w=0^+, and its same-charge mirror at -w0 has
          phi_1 ~ (w + w0) > 0 at w=0^-! Together they cancel => phi_1 = 0 at w=0, phi_2 > 0!
          Wait: at w=ell, monopole at +w0 has phi_1 > 0, mirror at 2*ell - w0 has phi_1 < 0 => phi_1 = 0 at w=ell too!
          WHOA! Check that against w0 = ell/2! At w0 = ell/2, the periodic chain is at ..., -ell/2, +ell/2, +3ell/2, ...
          So at w=0 (midway between -ell/2 and +ell/2), in the unitary-midplane chart we had phi_2 = 0, phi_1 = 1!
          Let's use THAT EXACT smooth chart (same as solve_s1_periodic, shifted by w -> w - w0!):
            - On w in [0, ell]: zero at (0, w0)!
            - At w = 0 (midplane between -w0 and +w0): phi_2 = 0, d_w phi_1 = 0, a_1 = -1 (wait: at w < w0, phi_1 < 0 -> -1!), a_2 = 0, d_w A_w = 0, A_r = 0!
            - At w = ell (midplane between +w0 and 2*ell-w0): phi_2 = 0, d_w phi_1 = 0, a_1 = +1, a_2 = 0, d_w A_w = 0, A_r = 0!
            - Wait: CHECK a_1(0, w) on axis rho=0!
              For 0 <= w < w0: phi_1 < 0, a_1 = -1 (Wait: remember G(phi) flipped both phi and a at w=0, giving hat_phi . a = +1!).
              Check! At w = 0: phi_1 = -1, a_1 = -1 => hat_phi . a = +1!
              At w = w0^-: phi_1 = 0^-, a_1 = -1 => wait: a_1 jumps from -1 (for w < w0) to +1 (for w > w0) at the monopole zero (0, w0)!
              Wait — NO! On the axis in the smooth hedgehog chart around (0, w0), phi_1 = (w-w0)/|w-w0| and a_1 = +1 on BOTH sides of w0!
              So in our smooth patch on w in [0, ell]:
              - w = 0 (w < w0): phi_1 -> -1, phi_2 = 0, a_1 = +1, a_2 = 0!
              - w = ell (w > w0): phi_1 -> +1, phi_2 = 0, a_1 = +1, a_2 = 0!
              - WAIT: check hat_phi . a at rho=0, w=0: (-1)(+1) = -1; at rho=0, w=ell: (+1)(+1) = +1!
              - Check far-field rho = rho_IR!
                th_inf(w) goes smoothly from pi (at w=0, phi=(-1,0)) through pi/2 (at w=w0, phi=(0,1)) to 0 (at w=ell, phi=(+1,0))!
                Take th_inf(w) = pi * (1 - w / ell)!
                Then (phi_1, phi_2) = (cos th_inf, sin th_inf)!
                And A_w(inf, w) = -d_w th_inf = +pi / ell! (Wait: check s=-1 sign! D_w p1 = d_w p1 + A_w p2 = (-sin th)(-pi/ell) + A_w sin th = 0 => A_w = -pi/ell! Wait: in solve_s1_periodic, th_inf = pi/2 - pi w / L, d_w p1 = d_w cos(th) = -sin(th)*(-pi/L) = +(pi/L) sin th, and with s=-1, dp1w = p1(w+dw) - (p1 cos(-Aw dw) - p2 sin(-Aw dw)) = (d_w p1 - Aw p2) dw! Wait: cos(-Aw dw)=1, -sin(-Aw dw)=+Aw dw -> -(p1 + Aw dw p2) = (d_w p1 - Aw p2) dw! So Aw = +pi/ell gives ZERO! EXACT!)
                And alpha_inf(w) = c(w) * (cos th_inf, sin th_inf), where c(w) = -1 + 2*w/ell!
                Check at w=0: c(0)=-1, (cos pi, sin pi)=(-1, 0) => a(inf, 0) = (+1, 0) = a(0, 0)! ZERO flux through w=0!!
                Check at w=ell: c(ell)=+1, (cos 0, sin 0)=(+1, 0) => a(inf, ell) = (+1, 0) = a(0, ell)! ZERO flux through w=ell!!
                Check flux through cylinder: Delta c = (+1) - (-1) = 2 => flux = 2*pi * 0.5 * 2 = 2*pi (which is w=2 on the orbifold since w_orb = (1/pi) int_{S^1 x I} F = 2)!!
                CHECK w0 = ell/2 symmetry: shift w -> w - ell/2 reproduces solve_s1_periodic(L=ell) EXACTLY!
                CHECK w0 -> 0^+: wait — as w0 -> 0, theta jumps from pi to 0 at w=0, while phi_1 is pinned at (0, w0) = (0, 0) (which approaches the fixed plane w=0 AND drags its mirror -w0 onto it simultaneously)!
    """
    if rho_IR is None:
        rho_IR = max(3.5 * ell, 24.0)
    rho = make_stretched_rho(rho_IR, Nr, rho_core=min(3.5, 0.4 * ell), frac_core=0.5)
    # Build non-uniform w grid containing w0 exactly, or fine uniform grid
    w = np.linspace(0.0, ell, Nw)
    j0 = int(np.argmin(np.abs(w - w0)))
    w0_grid = float(w[j0])
    dr = np.diff(rho)[:, None]
    dw = w[1] - w[0]
    rc = 0.5 * (rho[:-1] + rho[1:])[:, None]
    dr_t = np.zeros((Nr, 1))
    dr_t[0, 0] = 0.5 * dr[0, 0]
    dr_t[1:-1, 0] = 0.5 * (dr[:-1, 0] + dr[1:, 0])
    dr_t[-1, 0] = 0.5 * dr[-1, 0]

    R, W = np.meshgrid(rho, w, indexing='ij')
    # Distance to monopole at +w0_grid and mirror at -w0_grid (and +2*ell-w0_grid)
    r = np.sqrt(R**2 + (W - w0_grid)**2 + 1e-30)
    H = np.where(r < 1e-4, r / 3.0, 1.0 / np.tanh(r) - 1.0 / r)
    K = np.where(r < 1e-4, 1.0 - r**2 / 6.0, r / np.sinh(np.minimum(r, 50.0)))
    th0 = np.arctan2(R, W - w0_grid)   # 0 for w > w0, pi for w < w0, pi/2 at w=w0
    th_inf = np.pi * (1.0 - W / ell)   # pi at w=0, 0 at w=ell
    blend = 1.0 - np.exp(-(R / (0.35 * ell))**2)
    th = (1.0 - blend) * th0 + blend * th_inf
    p1 = H * np.cos(th); p2 = H * np.sin(th)
    c_inf = -1.0 + 2.0 * W / ell
    a1 = (1.0 - blend) * (1.0 - (1.0 - K) * np.sin(th0)**2) + blend * c_inf * np.cos(th_inf)
    a2 = (1.0 - blend) * ((1.0 - K) * np.sin(th0) * np.cos(th0)) + blend * c_inf * np.sin(th_inf)
    Aw = (1.0 - blend) * (R * (1.0 - K) / (r**2 + 1e-12)) + blend * (np.pi / ell)
    Ar = (1.0 - blend) * (-(W - w0_grid) * (1.0 - K) / (r**2 + 1e-12))

    # NOTE: factor 1 (NOT 2) for w in [0, ell] * 2*pi for phi * 0.5 for 1/2|.|^2 = pi!
    ww = np.ones((1, Nw)); ww[0, 0] = 0.5; ww[0, -1] = 0.5
    rho_n = rho[:, None]
    W_r = np.pi * rc * dr * dw * ww
    W_ar = W_r / (rc**2)
    W_w = np.pi * rho_n * dr_t * dw
    W_aw = np.where(rho_n > 0, W_w / np.maximum(rho_n**2, 1e-30), 0.0)
    W_pl = np.pi * rc * dr * dw
    W_n = np.pi * rho_n * dr_t * dw * ww
    W_c = np.where(rho_n > 0, W_n / np.maximum(rho_n**2, 1e-30), 0.0)

    th_e = np.pi * (1.0 - w / ell)
    c_e = -1.0 + 2.0 * w / ell

    def apply_bc(p1, p2, a1, a2, Aw, Ar):
        # rho = 0
        p2[0, :] = 0.0; p1[0, :] = p1[1, :]
        a1[0, :] = 1.0; a2[0, :] = 0.0
        Aw[0, :] = 0.0; Ar[0, :] = 0.0
        # Pin monopole zero at (0, j0)! (Fixes w0 cleanly against sliding back to ell/2!)
        p1[0, j0] = 0.0; p2[0, j0] = 0.0
        # w = 0
        p2[:, 0] = 0.0; p1[:, 0] = p1[:, 1]
        a1[:, 0] = 1.0; a2[:, 0] = 0.0
        Aw[:, 0] = Aw[:, 1]; Ar[:, 0] = 0.0
        # w = ell
        p2[:, -1] = 0.0; p1[:, -1] = p1[:, -2]
        a1[:, -1] = 1.0; a2[:, -1] = 0.0
        Aw[:, -1] = Aw[:, -2]; Ar[:, -1] = 0.0
        # rho = rho_IR
        p1[-1, :] = np.cos(th_e); p2[-1, :] = np.sin(th_e)
        a1[-1, :] = c_e * np.cos(th_e); a2[-1, :] = c_e * np.sin(th_e)
        Aw[-1, :] = np.pi / ell; Ar[-1, :] = 0.0

    def energy_and_grad(p1, p2, a1, a2, Aw, Ar):
        tr = -Ar[:-1, :] * dr
        ct, st = np.cos(tr), np.sin(tr)
        rp1 = p1[:-1, :]*ct - p2[:-1, :]*st; rp2 = p1[:-1, :]*st + p2[:-1, :]*ct
        dp1r = (p1[1:, :] - rp1) / dr; dp2r = (p2[1:, :] - rp2) / dr
        ra1 = a1[:-1, :]*ct - a2[:-1, :]*st; ra2 = a1[:-1, :]*st + a2[:-1, :]*ct
        da1r = (a1[1:, :] - ra1) / dr; da2r = (a2[1:, :] - ra2) / dr

        tw = -Aw[:, :-1] * dw
        cw, sw = np.cos(tw), np.sin(tw)
        wp1 = p1[:, :-1]*cw - p2[:, :-1]*sw; wp2 = p1[:, :-1]*sw + p2[:, :-1]*cw
        dp1w = (p1[:, 1:] - wp1) / dw; dp2w = (p2[:, 1:] - wp2) / dw
        wa1 = a1[:, :-1]*cw - a2[:, :-1]*sw; wa2 = a1[:, :-1]*sw + a2[:, :-1]*cw
        da1w = (a1[:, 1:] - wa1) / dw; da2w = (a2[:, 1:] - wa2) / dw

        Fwr = (Ar[:-1, 1:] - Ar[:-1, :-1]) / dw - (Aw[1:, :-1] - Aw[:-1, :-1]) / dr
        cr = a1 * p2 - a2 * p1
        p2m1 = p1**2 + p2**2 - 1.0

        E = (np.sum(W_r * (dp1r**2 + dp2r**2))
             + np.sum(W_ar * (da1r**2 + da2r**2))
             + np.sum(W_w * (dp1w**2 + dp2w**2))
             + np.sum(W_aw * (da1w**2 + da2w**2))
             + np.sum(W_pl * Fwr**2)
             + np.sum(W_c * cr**2)
             + np.sum(W_n * (0.25 * beta**2) * p2m1**2))

        gp1 = np.zeros_like(p1); gp2 = np.zeros_like(p2)
        ga1 = np.zeros_like(a1); ga2 = np.zeros_like(a2)
        gAw = np.zeros_like(Aw); gAr = np.zeros_like(Ar)

        c = 2.0 * W_r / dr
        gp1[1:, :] += c * dp1r; gp2[1:, :] += c * dp2r
        gp1[:-1, :] -= c * (dp1r*ct + dp2r*st)
        gp2[:-1, :] -= c * (-dp1r*st + dp2r*ct)
        gAr[:-1, :] += 2.0 * W_r * (-dp1r * rp2 + dp2r * rp1)

        c = 2.0 * W_ar / dr
        ga1[1:, :] += c * da1r; ga2[1:, :] += c * da2r
        ga1[:-1, :] -= c * (da1r*ct + da2r*st)
        ga2[:-1, :] -= c * (-da1r*st + da2r*ct)
        gAr[:-1, :] += 2.0 * W_ar * (-da1r * ra2 + da2r * ra1)

        c = 2.0 * W_w / dw
        gp1[:, 1:] += c * dp1w; gp2[:, 1:] += c * dp2w
        gp1[:, :-1] -= c * (dp1w*cw + dp2w*sw)
        gp2[:, :-1] -= c * (-dp1w*sw + dp2w*cw)
        gAw[:, :-1] += 2.0 * W_w * (-dp1w * wp2 + dp2w * wp1)

        c = 2.0 * W_aw / dw
        ga1[:, 1:] += c * da1w; ga2[:, 1:] += c * da2w
        ga1[:, :-1] -= c * (da1w*cw + da2w*sw)
        ga2[:, :-1] -= c * (-da1w*sw + da2w*cw)
        gAw[:, :-1] += 2.0 * W_aw * (-da1w * wa2 + da2w * wa1)

        cf = 2.0 * W_pl * Fwr
        gAr[:-1, 1:] += cf / dw; gAr[:-1, :-1] -= cf / dw
        gAw[1:, :-1] -= cf / dr; gAw[:-1, :-1] += cf / dr

        cc = 2.0 * W_c * cr
        gp2 += cc * a1; gp1 -= cc * a2
        ga1 += cc * p2; ga2 -= cc * p1
        cv = W_n * (beta**2) * p2m1
        gp1 += cv * p1; gp2 += cv * p2
        return E, (gp1, gp2, ga1, ga2, gAw, gAr)

    shape = (Nr, Nw)
    n_sz = Nr * Nw
    def pack(vs): return np.concatenate([v.ravel() for v in vs])
    def unpack(x): return tuple(x[k*n_sz:(k+1)*n_sz].reshape(shape) for k in range(6))

    def obj(x):
        vs = list(unpack(x))
        apply_bc(*vs)
        E, gs = energy_and_grad(*vs)
        gp1, gp2, ga1, ga2, gAw, gAr = [g.copy() for g in gs]
        # rho=0
        gp1[1, :] += gp1[0, :]; gp1[0, :] = 0.0; gp2[0, :] = 0.0
        ga1[0, :] = 0.0; ga2[0, :] = 0.0; gAw[0, :] = 0.0; gAr[0, :] = 0.0
        # pin at (0, j0) -> also zero gp1[1, j0]? Wait: better just pin p1[0,j0]=0 directly, don't add g[0,j0]
        # Already zeroed gp1[0, j0] above if we do it after:
        # Correction: zero (1, j0) contribution from (0, j0) cleanly by NOT copying gp1[0,j0]
        # Actually gp1[0, j0] was copied into gp1[1, j0]; undo that:
        gp1[1, j0] -= gs[0][0, j0]
        # Also pin p1[1, j0] = 0? No! Only (0, j0) is the zero; p1[1, j0] is at rho = dr > 0 where phi_2 > 0, phi_1 = 0!
        # w = 0
        gp1[:, 1] += gp1[:, 0]; gp1[:, 0] = 0.0; gp2[:, 0] = 0.0
        ga1[:, 0] = 0.0; ga2[:, 0] = 0.0
        gAw[:, 1] += gAw[:, 0]; gAw[:, 0] = 0.0; gAr[:, 0] = 0.0
        # w = ell
        gp1[:, -2] += gp1[:, -1]; gp1[:, -1] = 0.0; gp2[:, -1] = 0.0
        ga1[:, -1] = 0.0; ga2[:, -1] = 0.0
        gAw[:, -2] += gAw[:, -1]; gAw[:, -1] = 0.0; gAr[:, -1] = 0.0
        # rho = rho_IR
        for g in (gp1, gp2, ga1, ga2, gAw, gAr):
            g[-1, :] = 0.0
        return E, pack((gp1, gp2, ga1, ga2, gAw, gAr))

    apply_bc(p1, p2, a1, a2, Aw, Ar)
    res = minimize(obj, pack((p1, p2, a1, a2, Aw, Ar)), method='L-BFGS-B', jac=True,
                   options={'maxiter': maxiter, 'ftol': 1e-13, 'gtol': 1e-6})
    p1, p2, a1, a2, Aw, Ar = unpack(res.x)
    apply_bc(p1, p2, a1, a2, Aw, Ar)
    # Also compute exact Dirac-limit position potential relative to w0 = ell/2:
    # Delta_mu_Dirac(w0) = -(pi / (4 * g_{5,A}^2 * ell)) * [psi(w0/ell) + psi(1 - w0/ell) - 2 psi(1/2)]
    # Here g_{5,2} = 1 => g_{5,A} = 1/2 => 1 / (4 g_{5,A}^2) = 1 => -pi/ell * [...]
    u = w0_grid / ell
    dmu_dirac = -(np.pi / ell) * float(digamma(u) + digamma(1.0 - u) - 2.0 * digamma(0.5))
    return {
        "ell": float(ell),
        "w0": float(w0_grid),
        "w0_over_ell": float(u),
        "beta": float(beta),
        "rho_IR": float(rho_IR),
        "E_tot": float(res.fun),
        "dmu_dirac": dmu_dirac,
        "nit": int(res.nit),
        "success": bool(res.success),
        "phi_0_w0": float(np.hypot(p1[0, j0], p2[0, j0])),
        "phi_0_0": float(np.hypot(p1[0, 0], p2[0, 0])),
    }


if __name__ == "__main__":
    DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data")
    os.makedirs(DATA, exist_ok=True)
    with open(os.path.join(DATA, "b_curves.json")) as f:
        bc = json.load(f)
    b1_map = {r["beta"]: r["B1"] for r in bc["b1"]}
    c_dirac = np.pi * (np.euler_gamma - np.log(2.0))

    print("=== 2D S^1 Periodic Monopole-String Scan ===")
    print(f"Exact Dirac-limit matching constant: c_match^Dirac = pi*(gamma_E - ln 2) = {c_dirac:.8f}")
    s1_rows = []
    for beta in [0.0, 0.5, 1.0, 2.0, 4.0]:
        b1 = b1_map[beta]
        Ls = [4.0, 6.0, 8.0, 12.0, 20.0, 40.0] if beta in (0.0, 1.0) else [6.0, 12.0, 20.0]
        for L in Ls:
            rho_IR = max(3.5 * L, 24.0)
            Nr = 160 if L <= 12 else (200 if L <= 20 else 240)
            Nw = 64 if L <= 12 else (80 if L <= 20 else 112)
            row = solve_s1_periodic(L, beta, rho_IR=rho_IR, Nr=Nr, Nw=Nw,
                                    maxiter=4000, save_profile=(beta == 1.0 and L == 20.0))
            tail = (4.0 * np.pi / L) * np.log(rho_IR / L)
            dmu_match = row["E_tot"] - 4.0 * np.pi * b1 - tail
            c_match = dmu_match * L / 4.0   # units of 1 / (g_{5,A}^2 L)
            row["B1"] = b1
            row["tail"] = float(tail)
            row["dmu_match"] = float(dmu_match)
            row["c_match"] = float(c_match)
            # Also orbifold fixed-plane half-monopole at ell = L/2:
            # Delta_mu_fp = 0.5 * dmu_match - (pi/ell)*ln 2; in units of 1/(g_{5,A}^2 ell) = 2/(g_{5,A}^2 L):
            row["c_fp_eq"] = float(0.25 * (c_match - np.pi * np.log(2.0)))
            prof = row.pop("profile", None)
            if prof is not None:
                with open(os.path.join(DATA, "crossover_L20_b1.json"), "w") as pf:
                    json.dump(prof, pf, indent=2)
            s1_rows.append(row)
            print(f"  beta={beta:3.1f} L={L:4.1f} rho_IR={rho_IR:5.1f} ({Nr},{Nw}): E={row['E_tot']:.6f}  c_match={c_match:+.5f} (Dirac {c_dirac:+.5f})  nit={row['nit']} g={row['grad_inf']:.1e}")
            sys.stdout.flush()

    print("\n=== 2D Grid & rho_IR Convergence Table (beta=1.0, L=12.0) ===")
    conv_rows = []
    for (rho_IR, Nr, Nw) in [(36.0, 100, 40), (36.0, 160, 64), (36.0, 240, 96), (60.0, 200, 64), (96.0, 240, 64)]:
        row = solve_s1_periodic(12.0, 1.0, rho_IR=rho_IR, Nr=Nr, Nw=Nw, maxiter=4000)
        tail = (4.0 * np.pi / 12.0) * np.log(rho_IR / 12.0)
        c_match = (row["E_tot"] - 4.0 * np.pi * b1_map[1.0] - tail) * 12.0 / 4.0
        row["c_match"] = float(c_match)
        conv_rows.append(row)
        print(f"  rho_IR={rho_IR:4.1f} ({Nr},{Nw}) dr_min={row['dr_min']:.4f} dw={row['dw']:.4f}: E={row['E_tot']:.6f}  c_match={c_match:+.5f}  nit={row['nit']}")

    print("\n=== 2D Orbifold w=2 Bulk String Position Barrier V(w0) (ell=12.0, beta=1.0 & beta=0.0) ===")
    w0_rows = []
    for beta in [1.0, 0.0]:
        ell = 12.0
        rho_IR = 42.0
        E_mid = None
        for frac in [0.5, 0.4, 0.3, 0.25, 0.2, 0.15, 0.1, 0.07]:
            r = solve_orbifold_w2_position(ell, frac * ell, beta, rho_IR=rho_IR, Nr=160, Nw=121, maxiter=3500)
            if E_mid is None:
                E_mid = r["E_tot"]
            r["dmu_num"] = float(r["E_tot"] - E_mid)
            w0_rows.append(r)
            print(f"  beta={beta:3.1f} w0/ell={r['w0_over_ell']:.4f} (w0={r['w0']:.3f}): E={r['E_tot']:.5f}  dmu_num={r['dmu_num']:+.5f}  dmu_Dirac={r['dmu_dirac']:+.5f}  nit={r['nit']}")
            sys.stdout.flush()

    with open(os.path.join(DATA, "soliton2d_results.json"), "w") as f:
        json.dump({
            "c_match_dirac": float(c_dirac),
            "c_fp_dirac_f_orb_units": float(np.pi * (np.euler_gamma - 2.0 * np.log(2.0))),
            "s1_scan": s1_rows,
            "convergence": conv_rows,
            "w2_position_barrier": w0_rows,
        }, f, indent=2)
