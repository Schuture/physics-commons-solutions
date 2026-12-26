#!/usr/bin/env python3
"""
Branch-free single-spin finite-T partition sum for the KHGPS model:
  V(x) = x^4 / 24 + m x^2 / 2 - u x.
Using a fixed u-independent x-grid (refined around 0 and +/- sqrt(-6m))
gives a smooth, convex log-sum with mu' = beta*(<x^2>-<x>^2) before
roundoff. The quadrature and truncation of the x integral are approximate.
"""
import numpy as np


def single_spin_exact(u, m, beta, n_x=301):
    umax = float(np.max(np.abs(u)))
    x0 = np.sqrt(max(-6.0 * m, 0.0))
    xmax = max(x0, (6.0 * umax)**(1.0 / 3.0)) + 2.5
    if beta <= 50.0:
        x = np.linspace(-xmax, xmax, n_x)
    else:
        sig_t = min(1.0 / np.sqrt(beta * max(abs(m), 0.01) + np.sqrt(beta)), 0.05)
        nc = max(251, min(901, int(22 * np.sqrt(beta))))
        parts = [np.linspace(-xmax, xmax, nc)]
        for xc in (-x0, 0.0, x0):
            for span, npt in [(12.0 * sig_t, 41), (0.3, 31)]:
                parts.append(np.linspace(xc - span, xc + span, npt))
        x = np.unique(np.concatenate(parts))
        x = x[(x >= -xmax) & (x <= xmax)]
    dx = np.empty_like(x)
    dx[0] = 0.5 * (x[1] - x[0])
    dx[-1] = 0.5 * (x[-1] - x[-2])
    dx[1:-1] = 0.5 * (x[2:] - x[:-2])
    log_dx = np.log(dx)
    V0 = x**4 / 24.0 + 0.5 * m * x**2
    f_out = np.empty_like(u)
    mu_out = np.empty_like(u)
    mup_out = np.empty_like(u)
    for s in range(0, len(u), 128):
        uc = u[s:s + 128]
        E = V0[None, :] - uc[:, None] * x[None, :]
        E0 = E.min(axis=1, keepdims=True)
        lw = -beta * (E - E0) + log_dx[None, :]
        lm = lw.max(axis=1, keepdims=True)
        w = np.exp(lw - lm)
        Z = w.sum(axis=1)
        mu = (w @ x) / Z
        xx = (w @ (x * x)) / Z
        f_out[s:s + 128] = -E0[:, 0] + (lm[:, 0] + np.log(Z)) / beta
        mu_out[s:s + 128] = mu
        mup_out[s:s + 128] = beta * np.maximum(xx - mu * mu, 0.0)
    return f_out, mu_out, mup_out
