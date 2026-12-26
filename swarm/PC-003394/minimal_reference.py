"""Minimal SU(2)+Higgs comparison under the SAME B=140 and W0=1 rules.

Borrow the F2 threshold's critical temperature and y(T)-y(Tc) trajectory,
holding x constant in the minimal EFT. This is an illustrative reference
curve, not a 4D matching of a heavy continuation of F2.
"""

from __future__ import annotations
from functools import lru_cache
from dataclasses import replace
import json

import washout as w
import numpy as np
from dr_xsm import match_xsm_3d
from two_step import matched, TARGET
from run_revision import DATA, F2, write
from sphaleron_3d import Q_GAUGE_LO as q, EFTParams, solve_sphaleron_cheb
from scipy.integrate import solve_bvp, simpson
from scipy.optimize import brentq
from scipy.special import expit
from scipy.interpolate import BarycentricInterpolator


@lru_cache(maxsize=32)
def cubic(alpha, fine):
    """Reduced one-field O(3) bounce. Determine x by B=q*Bhat/x^(3/2)."""
    end = 52.0 if fine else 40.0
    tol = 1.0e-8 if fine else 3.0e-7
    z = np.linspace(0.0, end, 240)
    v = (3 + np.sqrt(9 - 8 * alpha)) / 4
    f = expit(0.75 * (1.2 / (1 - alpha) + 0.25 - z))

    def ode(z, Y):
        h, hp = Y
        return np.array([hp, h * (0.5 * alpha - 1.5 * h + h * h)])

    def bc(a, b):
        return np.array([a[1], b[0]])

    sol = solve_bvp(
        ode,
        bc,
        z,
        np.array([v * f, -v * 0.75 * f * (1 - f)]),
        S=np.diag([0.0, -2.0]),
        tol=tol,
        max_nodes=5000,
    )
    if not sol.success or sol.y[0, 0] < 0.5 or max(sol.y[1]) > 1.0e-5:
        raise RuntimeError(f"invalid reduced bounce at alpha={alpha}")
    z = np.linspace(0.0, end, 6401)
    h, hp = sol.sol(z)
    kin = 4 * np.pi * simpson(z * z * (0.5 * hp * hp), x=z)
    pot = 4 * np.pi * simpson(z * z * (0.25 * alpha * h * h - 0.5 * h**3 + 0.25 * h**4), x=z)
    virial = (kin + 3 * pot) / (kin + pot)
    if abs(virial) > 0.00001:
        raise RuntimeError("failed one-field bounce virial check")
    Bhat = kin + pot
    x = (q * Bhat / TARGET) ** (2 / 3)
    return x, Bhat, virial, max(sol.rms_residuals)


class UnitMinimum(EFTParams):
    """Potential difference factored exactly for y=1.5*q-x, v_phi=1.
    On an infinite radial map tiny roundoff in U(h)-U(1) would be
    magnified by large powers of the radius in the volume integral.
    """

    def V_hat(self, phi, sig):
        h = np.abs(phi)
        return (
            0.25 * (h - 1) ** 2 * (self.x * (h + 1) ** 2 - self.q * (2 * h + 1))
            + 0.5 * self.y_S * sig**2
            + 0.25 * self.x_S * sig**4
        )


@lru_cache(maxsize=32)
def energy_table(x, fine):
    """At fixed x the scaled sphaleron depends only on r=q/(x*v_phi)."""
    N, n = (110, 20) if fine else (80, 12)
    # Normalize v_phi=1 by scaling out the field amplitude.
    r = 0.5 * (1 + np.cos(np.pi * np.arange(n + 1) / n))
    vals, errors = [], []
    for s in r:
        p = UnitMinimum(x=x, y=x * (1.5 * s - 1), q=x * s)
        sol = solve_sphaleron_cheb(
            p,
            v_phi=1.0,
            s_vac=0.0,
            N=N,
            R_max=85.0,
            mapping="linear" if fine else "algebraic",
            map_L=5.0,
            tol=1.0e-10,
        )
        if abs(sol.derrick_rel) > 1.0e-6 or sol.res_norm > 1.0e-6:
            raise RuntimeError(
                f"sphaleron convergence at {x}, {s}: {sol.derrick_rel}, {sol.res_norm}"
            )
        vals.append(sol.E_tot)
        errors.append(abs(sol.derrick_rel))
    wi = (-1.0) ** np.arange(n + 1)
    wi[[0, -1]] *= 0.5
    return BarycentricInterpolator(r, vals, wi=wi), max(errors)


def evaluate(alpha, m, tc, fine, *, n=512, gauss=False):
    x, bhat, vir, resid = cubic(float(alpha), fine)
    y_c = q**2 / (2 * x)
    y_n = y_c * alpha
    ref = match_xsm_3d(m, tc)
    offset = y_c - ref["params"].y
    tn = brentq(lambda T: matched(m, T).y + offset - y_n, tc - 1.0, tc, xtol=1.0e-11)
    E, vir_sph = energy_table(x, fine)

    def at(t):
        mt = match_xsm_3d(m, t)
        return mt["params"].y + offset, mt["g3_sq_over_T"]

    def vphi(y):
        return (1.5 * q + np.sqrt(2.25 * q**2 - 4 * x * y)) / (2 * x)

    def action(y):
        vp = vphi(y)
        return 4 * np.pi * vp * E(q / (x * vp))

    def integrand(T):
        y, _ = np.array([at(t) for t in T]).T
        return 2 * w.N_RHO * np.exp(-action(y)) / w.hubble(T)

    span = 0.7 * tn
    if gauss:
        t, weights = np.polynomial.legendre.leggauss(20)
        edges = np.array([0.0, 0.02, 0.06, 0.15, 0.4, 1.0, 3.0, 10.0, 30.0, span])
        half = np.diff(edges) * 0.5
        dT = edges[:-1, None] + half[:, None] * (1 + t)
        W = (weights * half[:, None]).ravel() @ integrand(tn - dT.ravel())
    else:
        t = np.linspace(0.0, 1.0, n + 1)
        W = simpson(3 * span * t * t * integrand(tn - span * t**3), x=t)
    return dict(
        alpha=float(alpha),
        x=float(x),
        Bhat=bhat,
        B=q * bhat / x**1.5,
        bounce_virial=vir,
        bounce_residual=resid,
        max_abs_sphaleron_virial=vir_sph,
        T_c=tc,
        T_n=tn,
        y_c=y_c,
        y_n=y_n,
        vc_over_Tc=q / x * np.sqrt(at(tc)[1]),
        vn_over_Tn=vphi(y_n) * np.sqrt(at(tn)[1]),
        S3D_Tn=float(action(y_n)),
        W=float(W),
    )


def run():
    row = json.loads((DATA / "thresholds.json").read_text())["F2"][0]
    m = replace(F2, M_S=row["M_S"])
    tc = row["T_c"]
    out = {}
    for fine in [False, True]:
        target = lambda a: np.log(evaluate(a, m, tc, fine, gauss=fine)["W"])
        alpha = brentq(target, 0.72, 0.82, xtol=1.0e-11)
        r = evaluate(alpha, m, tc, fine, gauss=fine)
        r["W_by_intervals"] = {
            str(n): evaluate(alpha, m, tc, fine, n=n)["W"] for n in [128, 256, 512, 1024, 2048]
        }
        r["W_GL"] = evaluate(alpha, m, tc, fine, gauss=True)["W"]
        r["differences_F2_minus_minimal"] = {
            k: row[k] - r[k] for k in ("vc_over_Tc", "vn_over_Tn")
        }
        print(r, flush=True)
        out["finite_GL" if fine else "algebraic_Simpson"] = r
    write("minimal_reference", out)


if __name__ == "__main__":
    run()
