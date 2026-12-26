#!/usr/bin/env python3
"""
Synced substepped monotone Godunov / Crank-Nicolson HJB + Scharfetter-Gummel
Fokker-Planck solver for the KHGPS Parisi PDEs at T = 1/beta -> 0.
"""
import numpy as np
from scipy.linalg import solve_banded


def bernoulli(z):
    out = np.empty_like(z)
    small = np.abs(z) < 1e-4
    zs = z[small]
    out[small] = 1.0 - 0.5 * zs + zs * zs / 12.0 - zs**4 / 720.0
    bp = z > 500.0
    bn = z < -500.0
    out[bp] = 0.0
    out[bn] = -z[bn]
    mid = ~(small | bp | bn)
    out[mid] = z[mid] / np.expm1(z[mid])
    return out


def make_grid(umax=6.5, n_u=401, u_scale=0.005):
    smax = np.arcsinh(umax / u_scale)
    s = np.linspace(-smax, smax, n_u)
    u = u_scale * np.sinh(s)
    d = np.diff(u)
    h = np.empty(n_u)
    h[0] = 0.5 * d[0]
    h[-1] = 0.5 * d[-1]
    h[1:-1] = 0.5 * (d[:-1] + d[1:])
    inv_d = 1.0 / d
    dm, dp = d[:-1], d[1:]
    a1 = np.zeros(n_u); b1 = np.zeros(n_u); c1 = np.zeros(n_u)
    a1[1:-1] = dm / (dp * (dm + dp))
    c1[1:-1] = -dp / (dm * (dm + dp))
    b1[1:-1] = (dp - dm) / (dp * dm)
    ap = np.zeros(n_u); am = np.zeros(n_u)
    ap[:-1] = inv_d / h[:-1]
    am[1:] = inv_d / h[1:]
    ap[0] = 0.0
    am[-1] = 0.0
    return dict(u=u, d=d, h=h, inv_d=inv_d, a1=a1, b1=b1, c1=c1, ap=ap, am=am)


def derivs(f, g):
    inv_d = g["inv_d"]
    a1, b1, c1 = g["a1"], g["b1"], g["c1"]
    ap, am = g["ap"], g["am"]
    mu = np.empty_like(f)
    mu[1:-1] = a1[1:-1] * f[2:] + b1[1:-1] * f[1:-1] + c1[1:-1] * f[:-2]
    mu[0] = (f[1] - f[0]) * inv_d[0]
    mu[-1] = (f[-1] - f[-2]) * inv_d[-1]
    mup = np.empty_like(f)
    mup[1:-1] = ap[1:-1] * (f[2:] - f[1:-1]) - am[1:-1] * (f[1:-1] - f[:-2])
    mup[0] = (mu[1] - mu[0]) * inv_d[0]
    mup[-1] = (mu[-1] - mu[-2]) * inv_d[-1]
    return mu, mup


def f_substep_godunov(f_rhs, g, sdt, y):
    inv_d, ap, am = g["inv_d"], g["ap"], g["am"]
    n = len(f_rhs)
    fn = f_rhs.copy()
    inv_d_r = np.append(inv_d, 0.0)
    inv_d_l = np.insert(inv_d, 0, 0.0)
    for _ in range(12):
        df = (fn[1:] - fn[:-1]) * inv_d
        pL = np.empty(n); pL[1:] = df; pL[0] = df[0]
        pR = np.empty(n); pR[:-1] = df; pR[-1] = df[-1]
        aL = np.maximum(-pL, 0.0)
        aR = np.maximum(pR, 0.0)
        useR = aR >= aL
        gv = np.where(useR, aR, aL)
        fpp = np.zeros(n)
        fpp[1:-1] = ap[1:-1] * (fn[2:] - fn[1:-1]) - am[1:-1] * (fn[1:-1] - fn[:-2])
        fpp[0] = fpp[1]
        fpp[-1] = fpp[-2]
        R = fn - f_rhs - 0.5 * sdt * fpp - 0.5 * sdt * y * gv * gv
        R[0] = fn[0] - f_rhs[0] - 0.5 * sdt * (fpp[1] + y * gv[0]**2)
        R[-1] = fn[-1] - f_rhs[-1] - 0.5 * sdt * (fpp[-2] + y * gv[-1]**2)
        if np.max(np.abs(R)) < 1e-12 * (1.0 + np.max(np.abs(f_rhs))):
            break
        gp_R = np.where(useR & (pR > 0), pR, 0.0)
        gp_L = np.where((~useR) & (pL < 0), pL, 0.0)
        sup = -0.5 * sdt * ap - sdt * y * gp_R * inv_d_r
        sub = -0.5 * sdt * am + sdt * y * gp_L * inv_d_l
        diag = 1.0 + 0.5 * sdt * (ap + am) + sdt * y * (gp_R * inv_d_r - gp_L * inv_d_l)
        sup[0] = 0.0; sub[-1] = 0.0
        diag[0] = 1.0; diag[-1] = 1.0
        ab = np.zeros((3, n))
        ab[0, 1:] = sup[:-1]; ab[1, :] = diag; ab[2, :-1] = sub[1:]
        fn += solve_banded((1, 1), ab, -R)
    return fn


def f_substep_exact_ch(f_rhs, g, sdt, y):
    a1, b1, c1 = g["a1"], g["b1"], g["c1"]
    ap, am = g["ap"], g["am"]
    n = len(f_rhs)
    fn = f_rhs.copy()
    mu0, mup0 = derivs(f_rhs, g)
    rhs_e = f_rhs + 0.25 * sdt * (mup0 + y * mu0 * mu0)
    for _ in range(10):
        mu, mup = derivs(fn, g)
        R = fn - rhs_e - 0.25 * sdt * (mup + y * mu * mu)
        R[0] = fn[0] - f_rhs[0] - 0.5 * sdt * (mup0[1] + y * mu0[0]**2)
        R[-1] = fn[-1] - f_rhs[-1] - 0.5 * sdt * (mup0[-2] + y * mu0[-1]**2)
        if np.max(np.abs(R)) < 1e-12 * (1.0 + np.max(np.abs(f_rhs))):
            break
        diag = 1.0 + 0.25 * sdt * (ap + am) - 0.5 * sdt * y * mu * b1
        sup = -0.25 * sdt * ap - 0.5 * sdt * y * mu * a1
        sub = -0.25 * sdt * am - 0.5 * sdt * y * mu * c1
        diag[0] = 1.0; sup[0] = 0.0
        diag[-1] = 1.0; sub[-1] = 0.0
        ab = np.zeros((3, n))
        ab[0, 1:] = sup[:-1]; ab[1, :] = diag; ab[2, :-1] = sub[1:]
        fn += solve_banded((1, 1), ab, -R)
    return fn


def P_substep_sg(p, f_l, f_r, g, sdt, y):
    d, h = g["d"], g["h"]
    n = len(p)
    fm = 0.5 * (f_l + f_r)
    z = 2.0 * y * np.diff(fm)
    Bp = bernoulli(z) / (2.0 * d)
    Bm = bernoulli(-z) / (2.0 * d)
    diag = np.ones(n)
    diag[:-1] += sdt * Bm / h[:-1]
    diag[1:]  += sdt * Bp / h[1:]
    sup = -sdt * Bp / h[1:]
    sub = -sdt * Bm / h[:-1]
    ab = np.zeros((3, n))
    ab[0, 1:] = sup; ab[1, :] = diag; ab[2, :-1] = sub
    return solve_banded((1, 1), ab, p)


def step_f_chain(f_end, g, dtau, y, use_cn=False, godunov_step=None):
    n_sub = max(1, int(np.ceil(max(dtau * y / 0.025, dtau / 0.002))))
    n_sub = min(n_sub, 80)
    sdt = dtau / n_sub
    chain = []
    fn = f_end
    stepper = f_substep_exact_ch if use_cn else (godunov_step or f_substep_godunov)
    for _ in range(n_sub):
        fl = stepper(fn, g, sdt, y)
        chain.append((sdt, fl, fn))
        fn = fl
    chain.reverse()
    return fn, chain
