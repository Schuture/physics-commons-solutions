#!/usr/bin/env python3
"""Exact analytical tables and non-perturbative M=1, M=2 Fourier integrals (PC-002951)."""
import numpy as np
import sympy as sp
from scipy.special import betainc, gamma, j0

def alpha_d(d, x):
    x = np.asarray(x, dtype=float)
    out = np.zeros_like(x)
    m = (x > 0.0) & (x < 2.0)
    out[m] = betainc((d + 1) / 2.0, 0.5, np.clip(1.0 - x[m] ** 2 / 4.0, 0.0, 1.0))
    out[x <= 0.0] = 1.0
    return float(out) if out.ndim == 0 else out

def main():
    print('=== 1. Exact first-order constant b_d = d/2^d vs [1503] b_1503 = [2^d alpha_d(1;1)]^{-1} ===')
    print(f'{"d":>3s} {"alpha_d(1;1)":>13s} {"d*alpha_d(1;1)":>15s} {"b_d=d/2^d":>12s} {"b_1503":>12s} {"b_1503/b_d":>11s}')
    for d in [1, 2, 3, 4, 6, 8, 12, 20]:
        a1 = alpha_d(d, 1.0)
        bd = d / (2.0 ** d)
        b15 = 1.0 / ((2.0 ** d) * a1)
        print(f'{d:3d} {a1:13.8f} {d*a1:15.8f} {bd:12.8f} {b15:12.8f} {b15/bd:11.5f}')

    print('\n=== 2. Exact closed-form d=1 O(chi^2) formulas (K=1, x=|k|/K) ===')
    x, r, eta = sp.symbols('x r eta', positive=True)
    C2 = 2 - x
    C3 = (3 - x) ** 2 / 2
    T = (2 - x) * (4 - x) / 2
    D = (2 - x) ** 2
    ds2_shu_12 = sp.expand(-C3 / 6 + C2**2 / 4 + T / 2 - D / 2)
    ds2_hs_12 = sp.expand(-C3 / 4 + C2**2 / 8 + T / 2 - D / 8)
    lam = eta / (1 - eta)
    g_t12 = sp.series((lam / eta) * sp.exp(-lam * (x - 1)), eta, 0, 3).removeO().coeff(eta, 2)
    g_t23 = sp.series(sum((lam**m / (eta * sp.factorial(m - 1))) * (x - m)**(m - 1) * sp.exp(-lam * (x - m)) for m in [1, 2]), eta, 0, 3).removeO().coeff(eta, 2)
    g_t34 = sp.series(sum((lam**m / (eta * sp.factorial(m - 1))) * (x - m)**(m - 1) * sp.exp(-lam * (x - m)) for m in [1, 2, 3]), eta, 0, 4).removeO().coeff(eta, 3)
    print(f'dS2_SHU(1<x<2)   = {ds2_shu_12}   [at 1+: {ds2_shu_12.subs(x,1)}, at 2-: {ds2_shu_12.subs(x,2)}]')
    print(f'dS2_SHU(2<x<3)   = {sp.factor(-C3/6)}   [at 2+: {(-C3/6).subs(x,2)}, at 3-: 0]')
    print(f'dS2_Tonks(1<x<2) = {sp.expand(g_t12/4)}   (matches Mayer: {sp.simplify(ds2_hs_12 - g_t12/4) == 0})')
    print(f'dS2_Tonks(2<x<3) = {sp.factor(g_t23/4)}')
    print(f'dS3_Tonks(3<x<4) = {sp.factor(g_t34/8)}   vs SHU n=4: {sp.factor((4-x)**3 / (24 * 6))}')
    print(f'g2(0) = 1 - 2*chi + {2*sp.integrate((2-x)/2,(x,1,2))}*chi^2 + {2*(sp.integrate(ds2_shu_12,(x,1,2))+sp.integrate(-C3/6,(x,2,3)))}*chi^3 + O(chi^4)')
    print(f'tau_hat = chi^2 + {sp.integrate((1-x/2)**2,(x,1,2))}*chi^4 + {sp.integrate((2-x)*ds2_shu_12,(x,1,2))}*chi^5 + O(chi^6)')
    print(f'tau_hat(Tonks) = chi^2 + {sp.integrate((1-x/2)**2,(x,1,2))}*chi^4 + {sp.integrate((2-x)*g_t12/4,(x,1,2))}*chi^5 + O(chi^6)')
    h1 = sp.simplify(2 * sp.integrate(-sp.cos(x * r), (x, 0, 1)))
    h2 = sp.simplify(2 * sp.integrate((2 - x) / 2 * sp.cos(x * r), (x, 1, 2)))
    h3 = sp.simplify(2 * (sp.integrate(ds2_shu_12 * sp.cos(x * r), (x, 1, 2)) + sp.integrate((-C3 / 6) * sp.cos(x * r), (x, 2, 3))))
    print(f'h1(r) = {h1}')
    print(f'h2(r) = {h2}')
    print(f'h3(r) = {h3}')

    print('\n=== 3. Continuum d=2,3,4 O(chi) and O(chi^2) via 500k MC ball integration (K=1) ===')
    rng = np.random.default_rng(2026)
    n = 500000
    for d in [2, 3, 4]:
        def sample_ball(n, d):
            z = rng.normal(size=(n, d))
            z /= np.linalg.norm(z, axis=1, keepdims=True)
            rad = rng.uniform(0, 1, size=(n, 1)) ** (1.0 / d)
            return z * rad
        k1 = sample_ball(n, d)
        k2 = sample_ball(n, d)
        fac = (2.0 * d) ** 2
        print(f'-- d={d} --')
        print(f'  {"x":>5s} {"dS1":>9s} {"dS2_SHU":>10s} {"dS2_HS":>10s} {"SHU-HS":>9s} {"ratio":>8s}')
        for xv in [1.01, 1.25, 1.50, 1.75, 2.01, 2.25, 2.50, 2.75]:
            c2 = alpha_d(d, xv)
            v = np.zeros(d); v[0] = xv
            r1 = np.linalg.norm(v - k1, axis=1)
            r2 = np.linalg.norm(v - k2, axis=1)
            r12 = np.linalg.norm(k1 - k2, axis=1)
            c3 = np.mean(np.linalg.norm(v - k1 - k2, axis=1) < 1.0)
            m1 = r1 < 1.0
            t_val = np.mean(np.where(m1, alpha_d(d, r1), 0.0))
            d_val = np.mean((r1 < 1.0) & (r2 < 1.0) & (r12 < 1.0))
            ds1 = d * c2
            ds2_shu = fac * (-c3 / 6.0 + c2**2 / 4.0 + t_val / 2.0 - d_val / 2.0)
            ds2_hs = fac * (-c3 / 4.0 + c2**2 / 8.0 + t_val / 2.0 - d_val / 8.0)
            rat = ds2_shu / ds2_hs if abs(ds2_hs) > 1e-6 else float('nan')
            print(f'  {xv:5.2f} {ds1:+9.5f} {ds2_shu:+10.5f} {ds2_hs:+10.5f} {ds2_shu-ds2_hs:+9.5f} {rat:8.4f}')

    print('\n=== 4. Exact non-perturbative d=1 M=1 Bessel quadrature (S(1..3)) ===')
    rgrid = np.linspace(0, 40, 20001)
    ts = np.linspace(0, np.pi, 401)
    for N in [6, 8, 10, 12, 16, 20, 40, 100]:
        nn = N - 2
        ps = np.array([np.trapezoid(rgrid * (j0(rgrid) ** nn) * j0(rgrid * 2.0 * np.cos(t / 2.0)), rgrid) / (2 * np.pi) for t in ts])
        den = np.trapezoid(ps, ts)
        S1 = 1.0 + (N - 1) * np.trapezoid(np.cos(ts) * ps, ts) / den
        S2 = 1.0 + (N - 1) * np.trapezoid(np.cos(2 * ts) * ps, ts) / den
        S3 = 1.0 + (N - 1) * np.trapezoid(np.cos(3 * ts) * ps, ts) / den
        pred2 = 0.5 / N + 0.25 / (N * N)
        pred3 = -1.0 / (6.0 * N * N)
        print(f'  N={N:3d}: S(1)={S1:+.2e} | S(2)-1={S2-1:+.6f} (pert {pred2:+.6f}) | S(3)-1={S3-1:+.6f} (pert {pred3:+.6f})')

if __name__ == '__main__':
    main()
