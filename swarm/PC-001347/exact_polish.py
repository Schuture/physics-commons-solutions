#!/usr/bin/env python3
"""Exact Python-side polish (L-BFGS-B) + brute-force image-sum + phonon + elastic verification."""
import json, math, os, sys
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import verify_ka2d as vk
import phonon_check as pc

def polish_constant_P(rec, P_ext, gtol=1e-12, maxiter=1000):
    n = rec["n"]
    types = np.array(rec["types"], dtype=np.int64)
    ax0, bx0, by0 = map(float, rec["cell"])
    s0 = np.array(rec["s"], dtype=np.float64).ravel()
    x0 = np.concatenate([s0, [ax0, bx0, by0]])

    def fun(x):
        s = x[:2*n]
        ax, bx, by = x[2*n], x[2*n+1], x[2*n+2]
        if ax < 0.3 or by < 0.3:
            return 1e30, np.zeros_like(x)
        H = np.array([[ax, bx], [0.0, by]], dtype=np.float64)
        E, gc, st, A = vk.pair_energy_all_images([ax, bx, by], types, s)
        # g_s = H^T gc
        g_s = (H.T @ gc.T).T.ravel()
        # dE/dH = vir * H^{-T} (since vir = A * st = sum (f d^T) = (dE/dH) H^T => dE/dH = vir H^{-T})
        dEdH = (A * st) @ np.linalg.inv(H).T
        g_ax = dEdH[0, 0] + P_ext * by
        g_bx = dEdH[0, 1]
        g_by = dEdH[1, 1] + P_ext * ax
        g = np.concatenate([g_s, [g_ax, g_bx, g_by]])
        return E + P_ext * A, g

    res = minimize(fun, x0, jac=True, method="L-BFGS-B",
                   options={"gtol": gtol, "ftol": 0.0, "maxiter": maxiter})
    s = (res.x[:2*n].reshape(-1, 2) % 1.0).ravel()
    ax, bx, by = float(res.x[2*n]), float(res.x[2*n+1]), float(res.x[2*n+2])
    E, gc, st, A = vk.pair_energy_all_images([ax, bx, by], types, s)
    P_int = float(-0.5 * (st[0, 0] + st[1, 1]))
    out = dict(rec)
    out.update({
        "P_ext": float(P_ext),
        "energy": float(E),
        "e_per_n": float(E / n),
        "enthalpy": float(E + P_ext * A),
        "h_per_n": float((E + P_ext * A) / n),
        "area": float(A),
        "a_per_n": float(A / n),
        "rho": float(n / A),
        "cell": [ax, bx, by],
        "stress": [float(st[0, 0]), float(st[0, 1]), float(st[1, 1])],
        "P_int": P_int,
        "max_grad_cart": float(np.max(np.abs(gc))),
        "s_xy_abs": float(abs(st[0, 1])),
        "P_err": float(abs(P_int - P_ext)),
        "s": s.tolist(),
    })
    return out

def polish_fixed_area_shape(rec, target_rho=1.19, gtol=1e-12, maxiter=1000):
    n = rec["n"]
    types = np.array(rec["types"], dtype=np.int64)
    A0 = n / target_rho
    sqA0 = math.sqrt(A0)
    ax0, bx0, by0 = map(float, rec["cell"])
    sc = math.sqrt(A0 / abs(ax0 * by0))
    ax0 *= sc; bx0 *= sc; by0 *= sc
    eta0 = math.log(ax0 / sqA0)
    gam0 = bx0 / by0
    s0 = np.array(rec["s"], dtype=np.float64).ravel()
    x0 = np.concatenate([s0, [eta0, gam0]])

    def fun(x):
        s = x[:2*n]
        eta, gam = x[2*n], x[2*n+1]
        if abs(eta) > 2.5 or abs(gam) > 3.0:
            return 1e30, np.zeros_like(x)
        ax = sqA0 * math.exp(eta); by = sqA0 * math.exp(-eta); bx = gam * by
        H = np.array([[ax, bx], [0.0, by]], dtype=np.float64)
        E, gc, st, A = vk.pair_energy_all_images([ax, bx, by], types, s)
        g_s = (H.T @ gc.T).T.ravel()
        dEdH = (A * st) @ np.linalg.inv(H).T
        g_eta = dEdH[0, 0] * ax - dEdH[0, 1] * bx - dEdH[1, 1] * by
        g_gam = dEdH[0, 1] * by
        return E, np.concatenate([g_s, [g_eta, g_gam]])

    res = minimize(fun, x0, jac=True, method="L-BFGS-B",
                   options={"gtol": gtol, "ftol": 0.0, "maxiter": maxiter})
    s = (res.x[:2*n].reshape(-1, 2) % 1.0).ravel()
    eta, gam = float(res.x[2*n]), float(res.x[2*n+1])
    ax = sqA0 * math.exp(eta); by = sqA0 * math.exp(-eta); bx = gam * by
    E, gc, st, A = vk.pair_energy_all_images([ax, bx, by], types, s)
    P_int = float(-0.5 * (st[0, 0] + st[1, 1]))
    out = dict(rec)
    out.update({
        "P_ext": 0.0,
        "energy": float(E),
        "e_per_n": float(E / n),
        "area": float(A),
        "a_per_n": float(A / n),
        "rho": float(n / A),
        "cell": [ax, bx, by],
        "stress": [float(st[0, 0]), float(st[0, 1]), float(st[1, 1])],
        "P_int": P_int,
        "max_grad_cart": float(np.max(np.abs(gc))),
        "s_xy_abs": float(abs(st[0, 1])),
        "aniso_abs": float(abs(st[0, 0] - st[1, 1])),
        "s": s.tolist(),
    })
    return out

if __name__ == "__main__":
    print("exact_polish.py ready")
