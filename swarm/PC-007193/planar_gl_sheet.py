#!/usr/bin/env python3
"""Exact large-radius (r -> inf) 1D planar Ginzburg-Landau color-flux sheet coefficient.

Computes the exact O(1/r^2) sheet energy coefficient C_sheet^GL(w, g_s) of the
gl_cyl.cpp functional under strict color-flux exclusion (bc_had=2: a_8=0 for z<=0):

    C_sheet^GL = 2*pi * int_{-Lz}^{Lz} dz [
        (kappa_C(z) / (2 g_s^2)) (a_8'(z))^2
      + (1/2) K_Phi (f_Phi^bg(z))^2 (a_8(z) - a_8^inf)^2
    ],

where (f_Phi^bg(z), f_0^bg(z)) is the 1D vortex-free domain-wall solution and
a_8^inf = -2/sqrt(3) (Phi_8 = -4*pi/(sqrt(3)*g_s)).

Compares against the sharp-interface London (strongly type-II, xi << lam_C)
approximation Phi_8^2 / (4*pi*lam_C):
  A. Continuum 1D planar GL vs interface half-width w (including exact w -> 0 step)
  B. Strong type-II limit check: w -> 0 planar GL vs g_s (kappa_GL = lam_C/xi_Phi)
  C. Discrete-Nz verification matching gl_cyl.cpp discretization
  D. Coupled EM + proton 1D planar GL (P1, P2a, P2b - P2a) vs two-sided sharp London
"""
import argparse
import csv
import math
import numpy as np
from scipy.integrate import solve_bvp
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve

# Default GL parameters (identical to gl_cyl.cpp with --match_rhos 1)
KPhi = 1.0
K0 = 1.0
Kp = 1.0
lam1 = 0.5
lam2 = 0.5
lam0 = 0.5
lamp = 0.5
eps = 0.5
mPhi2_H = 1.0
mPhi2_Q = -1.0
m02_Q = 0.5
a8_inf = -2.0 / math.sqrt(3.0)


def solve_bulk_cfl():
    def pot(x):
        f, f0 = x
        S2 = 3.0 * f * f
        S4 = 3.0 * (f ** 4)
        return mPhi2_Q * S2 + lam1 * S2 * S2 + lam2 * S4 + m02_Q * f0 * f0 + lam0 * (f0 ** 4) - 2.0 * eps * f0 * (f ** 3)

    def grad(x):
        f, f0 = x
        gf = 6.0 * mPhi2_Q * f + 12.0 * (3.0 * lam1 + lam2) * (f ** 3) - 6.0 * eps * f0 * (f ** 2)
        g0 = 2.0 * m02_Q * f0 + 4.0 * lam0 * (f0 ** 3) - 2.0 * eps * (f ** 3)
        return np.array([gf, g0])

    f, f0 = 0.5, 0.12
    for _ in range(30):
        gf = 6.0 * mPhi2_Q * f + 12.0 * (3.0 * lam1 + lam2) * (f ** 3) - 6.0 * eps * f0 * (f ** 2)
        g0 = 2.0 * m02_Q * f0 + 4.0 * lam0 * (f0 ** 3) - 2.0 * eps * (f ** 3)
        if max(abs(gf), abs(g0)) < 1e-14:
            break
        Hff = 6.0 * mPhi2_Q + 36.0 * (3.0 * lam1 + lam2) * (f ** 2) - 12.0 * eps * f0 * f
        Hf0 = -6.0 * eps * (f ** 2)
        H00 = 2.0 * m02_Q + 12.0 * lam0 * (f0 ** 2)
        df, df0 = np.linalg.solve([[Hff, Hf0], [Hf0, H00]], [-gf, -g0])
        f += float(df)
        f0 += float(df0)
    vPhi_Q, v0_Q = float(f), float(f0)
    rhos_Q = K0 * v0_Q * v0_Q + KPhi * (3.0 * vPhi_Q * vPhi_Q) / 9.0
    m02_H = -2.0 * lam0 * (rhos_Q / K0)
    v0_H = math.sqrt(-m02_H / (2.0 * lam0))
    return vPhi_Q, v0_Q, v0_H, m02_H, rhos_Q


VPHI_Q, V0_Q, V0_H, M02_H, RHOS_Q = solve_bulk_cfl()


def solve_continuum_dw(w, Lz=16.0):
    """Solve 1D vortex-free domain wall (f_Phi^bg, f_0^bg) on [-Lz, Lz] with solve_bvp."""
    if w == 0.0:
        t = np.linspace(0.0, 1.0, 501)
        zL = -Lz * (1.0 - t)
        zR = Lz * t

        def ode_step(tt, y):
            fL, fpL, f0L, f0pL, fR, fpR, f0R, f0pR = y
            fppL = (mPhi2_H * fL + 2.0 * (3.0 * lam1 + lam2) * fL ** 3 - eps * f0L * fL ** 2) / KPhi
            f0ppL = (M02_H * f0L + 2.0 * lam0 * f0L ** 3 - eps * fL ** 3) / K0
            fppR = (mPhi2_Q * fR + 2.0 * (3.0 * lam1 + lam2) * fR ** 3 - eps * f0R * fR ** 2) / KPhi
            f0ppR = (m02_Q * f0R + 2.0 * lam0 * f0R ** 3 - eps * fR ** 3) / K0
            return Lz * np.vstack([fpL, fppL, f0pL, f0ppL, fpR, fppR, f0pR, f0ppR])

        def bc_step(ya, yb):
            return np.array([
                ya[1], ya[3], yb[5], yb[7],
                yb[0] - ya[4], yb[1] - ya[5], yb[2] - ya[6], yb[3] - ya[7],
            ])

        y0 = np.zeros((8, len(t)))
        y0[0] = VPHI_Q * 0.5 * (1.0 + np.tanh(zL / 0.7))
        y0[2] = V0_H + (V0_Q - V0_H) * 0.5 * (1.0 + np.tanh(zL / 0.7))
        y0[4] = VPHI_Q * 0.5 * (1.0 + np.tanh(zR / 0.7))
        y0[6] = V0_H + (V0_Q - V0_H) * 0.5 * (1.0 + np.tanh(zR / 0.7))
        sol = solve_bvp(ode_step, bc_step, t, y0, tol=1e-10, max_nodes=30000)
        assert sol.success, sol.message
        z_neg = -Lz * (1.0 - sol.x)
        z_pos = Lz * sol.x
        return z_neg, sol.y[0], sol.y[2], z_pos, sol.y[4], sol.y[6]

    zc = min(5.0 * max(w, 0.5), Lz - 1.0)
    z = np.concatenate([
        np.linspace(-Lz, -zc, 100, endpoint=False),
        np.linspace(-zc, zc, 400, endpoint=False),
        np.linspace(zc, Lz, 101),
    ])

    def ode_dw(zv, y):
        f, fp, f0, f0p = y
        s = 0.5 * (1.0 + np.tanh(zv / w))
        mP = mPhi2_H + (mPhi2_Q - mPhi2_H) * s
        m0 = M02_H + (m02_Q - M02_H) * s
        fpp = (mP * f + 2.0 * (3.0 * lam1 + lam2) * f ** 3 - eps * f0 * f ** 2) / KPhi
        f0pp = (m0 * f0 + 2.0 * lam0 * f0 ** 3 - eps * f ** 3) / K0
        return np.vstack([fp, fpp, f0p, f0pp])

    def bc_dw(ya, yb):
        return np.array([ya[1], ya[3], yb[1], yb[3]])

    s0 = 0.5 * (1.0 + np.tanh(z / w))
    y0 = np.vstack([VPHI_Q * s0, np.zeros_like(z), V0_H + (V0_Q - V0_H) * s0, np.zeros_like(z)])
    sol = solve_bvp(ode_dw, bc_dw, z, y0, tol=1e-10, max_nodes=30000)
    assert sol.success, sol.message
    z_all, f_all, f0_all = sol.x, sol.y[0], sol.y[2]
    m_neg = z_all <= 0.0
    m_pos = z_all >= 0.0
    z_neg = z_all[m_neg]
    if z_neg[-1] < 0.0:
        z_neg = np.append(z_neg, 0.0)
    f_neg = np.interp(z_neg, z_all, f_all)
    f0_neg = np.interp(z_neg, z_all, f0_all)
    z_pos = z_all[m_pos]
    if z_pos[0] > 0.0:
        z_pos = np.insert(z_pos, 0, 0.0)
    f_pos = np.interp(z_pos, z_all, f_all)
    f0_pos = np.interp(z_pos, z_all, f0_all)
    return z_neg, f_neg, f0_neg, z_pos, f_pos, f0_pos


def solve_continuum_sheet(w, gs=1.5, Lz_dw=16.0, Lz_u=None, dw_cache=None):
    """Solve 1D planar color-flux sheet u(z) = 1 - a8(z)/a8_inf on [0, Lz_u]."""
    lamC = 1.0 / (gs * math.sqrt(KPhi) * VPHI_Q)
    Phi8 = -4.0 * math.pi / (math.sqrt(3.0) * gs)
    C_london = Phi8 ** 2 / (4.0 * math.pi * lamC)
    if Lz_u is None:
        Lz_u = min(Lz_dw, max(8.0, 14.0 * lamC)) if Lz_dw >= 14.0 * lamC else max(Lz_dw, 14.0 * lamC)

    if dw_cache is not None:
        z_neg, f_neg, f0_neg, z_pos, f_pos, f0_pos = dw_cache
    else:
        z_neg, f_neg, f0_neg, z_pos, f_pos, f0_pos = solve_continuum_dw(w, Lz=Lz_dw)

    _, uniq = np.unique(z_pos, return_index=True)
    cs_f = CubicSpline(z_pos[uniq], f_pos[uniq])

    zc = min(max(5.0 * max(w, 0.5), 8.0), Lz_u - 0.5)
    zp = np.concatenate([
        np.linspace(0.0, zc, 350, endpoint=False),
        np.linspace(zc, Lz_u, 251),
    ])

    def ode_u(zv, yu):
        u, up = yu
        fi = np.where(zv <= Lz_dw, cs_f(np.minimum(zv, Lz_dw)), VPHI_Q)
        upp = (gs ** 2) * KPhi * (fi ** 2) * u
        return np.vstack([up, upp])

    def bc_u(ya, yb):
        return np.array([ya[0] - 1.0, yb[0] - 0.0])

    yu0 = np.vstack([np.exp(-zp / lamC), -np.exp(-zp / lamC) / lamC])
    su = solve_bvp(ode_u, bc_u, zp, yu0, tol=1e-10, max_nodes=30000)
    assert su.success, su.message
    ze, ue, upe = su.x, su.y[0], su.y[1]
    fe = np.where(ze <= Lz_dw, cs_f(np.minimum(ze, Lz_dw)), VPHI_Q)

    C_gauge = float(2.0 * math.pi * (a8_inf ** 2 / (2.0 * gs ** 2)) * np.trapezoid(upe ** 2, ze))
    C_kin_pos = float(2.0 * math.pi * (0.5 * KPhi * a8_inf ** 2) * np.trapezoid((fe ** 2) * (ue ** 2), ze))
    C_kin_neg = float(2.0 * math.pi * (0.5 * KPhi * a8_inf ** 2) * np.trapezoid(f_neg ** 2, z_neg))
    C_zpos_ibp = float(2.0 * math.pi * (a8_inf ** 2 / (2.0 * gs ** 2)) * (-upe[0]))
    assert abs((C_gauge + C_kin_pos) - C_zpos_ibp) / max(1.0, abs(C_zpos_ibp)) < 1e-4, f"IBP mismatch: {C_gauge + C_kin_pos} vs {C_zpos_ibp}"
    C_bar = float(2.0 * math.pi * (
        np.trapezoid(K0 * f0_neg ** 2 + (1.0 / 3.0) * KPhi * f_neg ** 2, z_neg)
        + np.trapezoid(K0 * f0_pos ** 2 + (1.0 / 3.0) * KPhi * f_pos ** 2, z_pos)
    ))
    # Exact depletion and evanescent-tail lengths governing 1/lamC asymptotics
    ell_dep = float(np.trapezoid(1.0 - (f_pos / VPHI_Q) ** 2, z_pos))
    ell_tail = float(np.trapezoid((f_neg / VPHI_Q) ** 2, z_neg))
    ell_eff = ell_dep - ell_tail
    return {
        "w": w, "gs": gs, "lamC": lamC, "C_london": C_london,
        "C_tot": C_gauge + C_kin_pos + C_kin_neg,
        "C_gauge": C_gauge, "C_kin_pos": C_kin_pos, "C_kin_neg": C_kin_neg,
        "C_zpos": C_gauge + C_kin_pos,
        "f0_over_vQ": float(f_pos[0] / VPHI_Q),
        "ell_dep": ell_dep, "ell_tail": ell_tail, "ell_eff": ell_eff,
        "ratio_to_london": (C_gauge + C_kin_pos + C_kin_neg) / C_london,
        "zpos_to_london": (C_gauge + C_kin_pos) / C_london,
        "C_bar": C_bar,
    }


def solve_discrete_dw(w, Nz, Lz=16.0, use_p=False, mp2_H=-1.0, mp2_Q=2.0, mid_step=False):
    """Solve discrete 1D domain wall using the exact gl_cyl.cpp z-discretization."""
    dz = 2.0 * Lz / (Nz - 1)
    zg = np.linspace(-Lz, Lz, Nz)
    if w <= 1e-6:
        sg = np.where(zg > 0.0, 1.0, 0.0)
        sg[np.abs(zg) < 1e-12] = 0.5 if mid_step else 1.0
    else:
        sg = 0.5 * (1.0 + np.tanh(zg / w))
    mPg = mPhi2_H + (mPhi2_Q - mPhi2_H) * sg
    m0g = M02_H + (m02_Q - M02_H) * sg
    mpg = mp2_H + (mp2_Q - mp2_H) * sg
    wz = np.full(Nz, dz)
    wz[0] = 0.5 * dz
    wz[-1] = 0.5 * dz

    def fg(y):
        f = y[:Nz]
        f0 = y[Nz:2 * Nz]
        S2 = 3.0 * f * f
        S4 = 3.0 * f ** 4
        V = mPg * S2 + lam1 * S2 ** 2 + lam2 * S4 + m0g * f0 ** 2 + lam0 * f0 ** 4 - 2.0 * eps * f0 * f ** 3
        df = np.diff(f)
        df0 = np.diff(f0)
        E = np.sum(V * wz) + np.sum((3.0 * KPhi * (df / dz) ** 2 + K0 * (df0 / dz) ** 2) * dz)
        gf = (6.0 * mPg * f + 12.0 * (3.0 * lam1 + lam2) * f ** 3 - 6.0 * eps * f0 * f ** 2) * wz
        g0 = (2.0 * m0g * f0 + 4.0 * lam0 * f0 ** 3 - 2.0 * eps * f ** 3) * wz
        c_f = 6.0 * KPhi / dz
        c_0 = 2.0 * K0 / dz
        gf[:-1] -= c_f * df
        gf[1:] += c_f * df
        g0[:-1] -= c_0 * df0
        g0[1:] += c_0 * df0
        if use_p:
            fp = y[2 * Nz:]
            dfp = np.diff(fp)
            E += np.sum((mpg * fp ** 2 + lamp * fp ** 4) * wz) + np.sum(Kp * (dfp / dz) ** 2 * dz)
            gp = (2.0 * mpg * fp + 4.0 * lamp * fp ** 3) * wz
            c_p = 2.0 * Kp / dz
            gp[:-1] -= c_p * dfp
            gp[1:] += c_p * dfp
            return E, np.concatenate([gf, g0, gp])
        return E, np.concatenate([gf, g0])

    y0 = [VPHI_Q * sg, V0_H + (V0_Q - V0_H) * sg]
    if use_p:
        y0.append(1.0 * (1.0 - sg))
    res = minimize(fg, np.concatenate(y0), jac=True, method="L-BFGS-B",
                   options={"gtol": 1e-12, "ftol": 1e-16, "maxiter": 5000})
    assert res.success, res.message
    f = res.x[:Nz]
    f0 = res.x[Nz:2 * Nz]
    fp = res.x[2 * Nz:] if use_p else None
    return zg, wz, dz, f, f0, fp


def solve_discrete_e0_sheet(w, Nz, gs=1.5, Lz=16.0):
    zg, wz, dz, f, f0, _ = solve_discrete_dw(w, Nz, Lz=Lz, use_p=False)
    free_idx = [j for j in range(Nz) if zg[j] > 0.0 and j < Nz - 1]
    nf = len(free_idx)
    idx_map = {j: k for k, j in enumerate(free_idx)}
    A = np.zeros((nf, nf))
    rhs = np.zeros(nf)
    c_z = 1.0 / (gs * gs * dz)
    for k, j in enumerate(free_idx):
        A[k, k] = KPhi * f[j] ** 2 * wz[j] + 2.0 * c_z
        if (j - 1) in idx_map:
            A[k, idx_map[j - 1]] = -c_z
        else:
            rhs[k] += c_z * (-a8_inf)
        if (j + 1) in idx_map:
            A[k, idx_map[j + 1]] = -c_z
    u_free = np.linalg.solve(A, rhs)
    a8 = np.zeros(Nz)
    for k, j in enumerate(free_idx):
        a8[j] = a8_inf + u_free[k]
    a8[Nz - 1] = a8_inf
    Cg = float(2.0 * math.pi * np.sum((1.0 / (2.0 * gs * gs)) * (np.diff(a8) / dz) ** 2 * dz))
    Ckp = float(2.0 * math.pi * np.sum(0.5 * KPhi * (f[zg > 0] ** 2) * ((a8[zg > 0] - a8_inf) ** 2) * wz[zg > 0]))
    Ckn = float(2.0 * math.pi * np.sum(0.5 * KPhi * (f[zg <= 0] ** 2) * ((a8[zg <= 0] - a8_inf) ** 2) * wz[zg <= 0]))
    Cbar = float(2.0 * math.pi * np.sum((K0 * f0 ** 2 + (1.0 / 3.0) * KPhi * f ** 2) * wz))
    return {"w": w, "Nz": Nz, "dz": dz, "C_tot": Cg + Ckp + Ckn, "C_gauge": Cg,
            "C_kin_pos": Ckp, "C_kin_neg": Ckn, "C_bar": Cbar}


def solve_proton_em_planar(w, e_em=0.6, gs_em=1.5, Nz=641, Lz=16.0):
    """Exact coupled (a_8, a_em) 1D planar GL sheet coefficient for P1, P2a, P2b."""
    gM = math.hypot(e_em, 0.5 * math.sqrt(3.0) * gs_em)
    cQ = (0.5 * math.sqrt(3.0) * gs_em) / gM
    sQ = e_em / gM
    lamM = 1.0 / (gM * math.sqrt(4.0 / 3.0) * VPHI_Q)
    lamP = 1.0 / (math.sqrt(8.0) * e_em * 1.0)
    PhiMp = -math.pi / gM
    sharp_2s = PhiMp ** 2 / (4.0 * math.pi * (lamM + sQ * sQ * lamP))

    zg, wz, dz, f, f0, fp = solve_discrete_dw(w, Nz=Nz, Lz=Lz, use_p=True, mid_step=True)
    s23 = 2.0 / math.sqrt(3.0)

    def solve_case(n1, np_v):
        a8_star = -(2.0 / math.sqrt(3.0)) * n1
        a8_top = (cQ ** 2) * a8_star - (np_v / math.sqrt(3.0)) * (cQ ** 2)
        aem_top = (sQ ** 2) * (0.5 * math.sqrt(3.0) * a8_star) + 0.5 * np_v * (cQ ** 2)
        aem_bot = 0.5 * np_v
        f8 = [j for j in range(Nz) if zg[j] > 0.0 and j < Nz - 1]
        fe = [j for j in range(1, Nz - 1)]
        m8 = {j: k for k, j in enumerate(f8)}
        me = {j: len(f8) + k for k, j in enumerate(fe)}
        ntot = len(f8) + len(fe)
        H = lil_matrix((ntot, ntot))
        b = np.zeros(ntot)

        def add_quad(coeffs, val_const, weight):
            for i1, c1 in coeffs:
                b[i1] -= 2.0 * weight * c1 * val_const
                for i2, c2 in coeffs:
                    H[i1, i2] += 2.0 * weight * c1 * c2

        for j in range(Nz - 1):
            cl, vc = [], 0.0
            for jj, sgn in ((j + 1, 1.0), (j, -1.0)):
                if jj in m8:
                    cl.append((m8[jj], sgn))
                else:
                    vc += sgn * (a8_top if jj == Nz - 1 else 0.0)
            if cl:
                add_quad(cl, vc, 1.0 / (2.0 * gs_em ** 2 * dz))
            cl, vc = [], 0.0
            for jj, sgn in ((j + 1, 1.0), (j, -1.0)):
                if jj in me:
                    cl.append((me[jj], sgn))
                else:
                    vc += sgn * (aem_top if jj == Nz - 1 else aem_bot)
            if cl:
                add_quad(cl, vc, 1.0 / (2.0 * e_em ** 2 * dz))

        for j in range(Nz):
            cl, vc = [], -a8_star
            if j in m8:
                cl.append((m8[j], 1.0))
            else:
                vc += (a8_top if j == Nz - 1 else 0.0)
            if j in me:
                cl.append((me[j], s23))
            else:
                vc += s23 * (aem_top if j == Nz - 1 else aem_bot)
            if cl:
                add_quad(cl, vc, 0.5 * KPhi * f[j] ** 2 * wz[j])
            cl, vc = [], float(np_v)
            if j in me:
                cl.append((me[j], -2.0))
            else:
                vc += -2.0 * (aem_top if j == Nz - 1 else aem_bot)
            if cl:
                add_quad(cl, vc, Kp * fp[j] ** 2 * wz[j])

        sol_v = spsolve(H.tocsc(), b)
        a8 = np.zeros(Nz)
        aem = np.zeros(Nz)
        a8[Nz - 1] = a8_top
        aem[0] = aem_bot
        aem[Nz - 1] = aem_top
        for j, k in m8.items():
            a8[j] = sol_v[k]
        for j, k in me.items():
            aem[j] = sol_v[k]
        Eg = float(2.0 * math.pi * np.sum((1.0 / (2.0 * gs_em ** 2) * (np.diff(a8) / dz) ** 2
                                           + 1.0 / (2.0 * e_em ** 2) * (np.diff(aem) / dz) ** 2) * dz))
        Ek = float(2.0 * math.pi * np.sum((0.5 * KPhi * f ** 2 * (a8 + s23 * aem - a8_star) ** 2
                                           + Kp * fp ** 2 * (np_v - 2.0 * aem) ** 2) * wz))
        return Eg + Ek, Eg, Ek

    E_P1, Eg1, Ek1 = solve_case(0, -1)
    E_P2a, _, _ = solve_case(1, -2)
    E_P2b, _, _ = solve_case(1, +2)
    return {
        "w": w, "e": e_em, "gs": gs_em, "sharp_2sided_P1": sharp_2s,
        "P1_tot": E_P1, "P1_gauge": Eg1, "P1_kin": Ek1,
        "P1_ratio_to_2s_london": E_P1 / sharp_2s,
        "P2a_tot": E_P2a, "P2b_tot": E_P2b, "P2b_minus_P2a": E_P2b - E_P2a,
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default="", help="Optional path to write planar_gl_sheet.csv")
    args = ap.parse_args()

    xi_ref = 1.0 / math.sqrt(2.0)
    print(f"Bulk CFL min: vPhi_Q={VPHI_Q:.10f}, v0_Q={V0_Q:.10f}, v0_H={V0_H:.10f}, m02_H={M02_H:.10f}")
    rows = []

    print("\n=== A. Continuum 1D Planar GL Sheet Coefficient vs Interface Width w (e=0, gs=1.5, Lz=16) ===")
    print(f"{'w':>6} | {'C_tot':>8} | {'C_gauge':>8} | {'C_kin+':>8} | {'C_kin-':>8} | {'f(0)/vQ':>7} | {'ell_dep':>7} | {'ell_eff':>7} | {'GL/Lon':>7} | {'C_bar':>8}")
    for w in [4.0, 2.0, 1.0, 0.5, 0.25, 0.1, 0.01, 0.0]:
        r = solve_continuum_sheet(w, gs=1.5, Lz_dw=16.0, Lz_u=16.0)
        print(f"{w:6.2f} | {r['C_tot']:8.5f} | {r['C_gauge']:8.5f} | {r['C_kin_pos']:8.5f} | "
              f"{r['C_kin_neg']:8.5f} | {r['f0_over_vQ']:7.4f} | {r['ell_dep']:7.4f} | {r['ell_eff']:7.4f} | "
              f"{r['ratio_to_london']:7.4f} | {r['C_bar']:8.4f}")
        rows.append({"suite": "w_scan_continuum", **r, "kap_GL": r["lamC"] / xi_ref})

    print("\n=== B. Strong Type-II (London) Limit: w=0 Planar GL vs g_s (kappa_GL = lam_C/xi_Phi) ===")
    print(f"{'gs':>6} | {'lamC':>7} | {'kap_GL':>7} | {'C_London':>8} | {'C_GL(w=0)':>9} | {'C_z>0':>8} | {'GL/Lon':>7} | {'(z>0)/Lon':>9} | {'(1-GL/L)*lamC':>13}")
    dw0 = solve_continuum_dw(0.0, Lz=30.0)
    for gs in [4.0, 3.0, 2.0, 1.5, 1.0, 0.5, 0.25, 0.1, 0.05]:
        lamC = 1.0 / (gs * VPHI_Q)
        r = solve_continuum_sheet(0.0, gs=gs, Lz_dw=30.0, Lz_u=max(30.0, 14.0 * lamC), dw_cache=dw0)
        eff_shift = (1.0 - r["ratio_to_london"]) * lamC
        print(f"{gs:6.2f} | {r['lamC']:7.3f} | {r['lamC']/xi_ref:7.2f} | {r['C_london']:8.4f} | "
              f"{r['C_tot']:9.4f} | {r['C_zpos']:8.4f} | {r['ratio_to_london']:7.4f} | {r['zpos_to_london']:9.4f} | {eff_shift:13.5f}")
        rows.append({"suite": "gs_scan_w0_continuum", **r, "kap_GL": r["lamC"] / xi_ref})
    print(f"  Exact w=0 depletion lengths: ell_dep(0)={r['ell_dep']:.5f}, ell_tail(0)={r['ell_tail']:.5f}, ell_eff(0)={r['ell_eff']:.5f}")

    print("\n=== B2. Finite-Width w=1.0 Planar GL vs g_s (Matching 2D gl_cyl kappa_GL Checks) ===")
    print(f"{'gs':>6} | {'lamC':>7} | {'kap_GL':>7} | {'C_London':>8} | {'C_GL(w=1)':>9} | {'C_gauge':>8} | {'GL/Lon':>7}")
    for gs, Lz_t in [(3.0, 16.0), (1.5, 16.0), (0.5, 24.0)]:
        r = solve_continuum_sheet(1.0, gs=gs, Lz_dw=Lz_t, Lz_u=Lz_t)
        print(f"{gs:6.2f} | {r['lamC']:7.3f} | {r['lamC']/xi_ref:7.2f} | {r['C_london']:8.4f} | "
              f"{r['C_tot']:9.4f} | {r['C_gauge']:8.4f} | {r['ratio_to_london']:7.4f}")
        rows.append({"suite": "gs_scan_w1_continuum", **r, "kap_GL": r["lamC"] / xi_ref})

    print("\n=== C. Discrete-Nz Planar GL Matching gl_cyl.cpp (e=0, gs=1.5, Lz=16) ===")
    for w in [1.0, 0.1]:
        for Nz in [65, 129, 257]:
            rd = solve_discrete_e0_sheet(w, Nz=Nz, gs=1.5, Lz=16.0)
            print(f"  w={w:4.2f}, Nz={Nz:3d} (dz={rd['dz']:5.3f}): C_tot={rd['C_tot']:.5f} "
                  f"(Cg={rd['C_gauge']:.5f}, Ck+={rd['C_kin_pos']:.5f}, Ck-={rd['C_kin_neg']:.5f}), C_bar={rd['C_bar']:.4f}")

    print("\n=== D. Coupled EM + Proton 1D Planar GL (e=0.6, gs=1.5, mp2_H=-1, mp2_Q=2, bc_had=2) ===")
    for w in [1.0, 0.5, 0.25, 0.1, 0.0]:
        rp = solve_proton_em_planar(w, e_em=0.6, gs_em=1.5, Nz=641, Lz=16.0)
        print(f"  w={w:4.2f}: P1={rp['P1_tot']:.5f} (sharp 2-sided London={rp['sharp_2sided_P1']:.5f}, "
              f"ratio={rp['P1_ratio_to_2s_london']:.4f}) | P2a={rp['P2a_tot']:.2e}, P2b-P2a={rp['P2b_minus_P2a']:.5f}")

    if args.csv:
        keys = ["suite", "w", "gs", "lamC", "kap_GL", "C_london", "C_tot", "C_gauge",
                "C_kin_pos", "C_kin_neg", "C_zpos", "f0_over_vQ", "ell_dep", "ell_tail", "ell_eff",
                "ratio_to_london", "zpos_to_london", "C_bar"]
        with open(args.csv, "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=keys)
            wr.writeheader()
            wr.writerows(rows)
        print(f"\nWrote {len(rows)} rows to {args.csv}")


if __name__ == "__main__":
    main()
