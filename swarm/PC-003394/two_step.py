"""Tree-level Z2 axis-to-axis transition, with S dynamical in the bubble.

Temperatures and M_S in GeV. B is the dimensionless O(3) action. Only the
monotone, nodeless branch in the benchmark range is sought. The point
B = 140 on its rising (with T) side is our nucleation proxy.
"""

from __future__ import annotations

import os

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

from dataclasses import dataclass
import numpy as np
from scipy.integrate import solve_bvp, simpson
from scipy.linalg import eig_banded
from scipy.optimize import brentq, minimize_scalar
from scipy.special import expit
from dr_xsm import match_xsm_3d

TARGET = 140.0
G_STAR = 107.75


def matched(model, T):
    return match_xsm_3d(model, float(T))["params"]


def strength(m):
    p = m["params"]
    return float(np.sqrt(-p.y / p.x * m["g3_sq_over_T"]))


def delta_V(p):
    """Symmetric (singlet) minus broken free energy in units of g3^6."""
    return p.y**2 / (4 * p.x) - p.y_S**2 / (4 * p.x_S)


def critical(model):
    # Cross the signed *unsquared* degeneracy condition, then check both
    # curvatures. A sign-change scan of Delta V on a coarse mesh can miss Tc.
    def signed(T):
        p = matched(model, T)
        return p.y / np.sqrt(p.x) - p.y_S / np.sqrt(p.x_S)

    T = brentq(signed, 50.0, 160.0, xtol=1e-10)
    m = match_xsm_3d(model, T)
    p = m["params"]
    if not (
        p.x > 0
        and p.x_S > 0
        and p.y < 0
        and p.y_S < 0
        and p.x_HS > 2 * np.sqrt(p.x * p.x_S)
        and signed(T - 0.001) < 0
    ):
        raise ValueError(f"outside the two-step branch at {model}")
    return dict(
        T_c=T,
        vc_over_Tc=strength(m),
        x_Tc=p.x,
        y_Tc=p.y,
        x_S_Tc=p.x_S,
        yS_Tc=p.y_S,
        x_HS_Tc=p.x_HS,
        mass_terms_Tc=m["mass_log_terms"],
    )


def difference(f, t, step=0.005):
    return (f(t + step) - f(t - step)) / (2 * step)


def scaled(p):
    """z=sqrt(-y)*rho, (u,w)=(phi,sigma)/sqrt(-y/x), rho=g3^2 r."""
    return np.array([p.x_HS / (2 * p.x), p.x_S / p.x, p.y_S / p.y, np.sqrt(-p.y) / p.x])


@dataclass
class Bubble:
    B: float
    virial: float
    residual: float
    a: float
    b: float
    d: float
    z: np.ndarray
    u: np.ndarray
    w: np.ndarray
    # gradient of the on-shell action with respect to a,b,d,sqrt(-y)/x
    gradient: np.ndarray

    def eigenvalues(self, n=600):
        """Lowest radial eigenvalues in z units. FD for z*(delta u,delta w)
        with Dirichlet ends. The two fields are interlaced to keep bandwidth 2.
        """
        z, dz = np.linspace(0.0, self.z[-1], n + 1, retstep=True)
        u = np.interp(z[1:-1], self.z, self.u)
        w = np.interp(z[1:-1], self.z, self.w)
        ab = np.zeros((3, 2 * (n - 1)))
        ab[0, ::2] = 2 / dz**2 - 1 + 3 * u * u + self.a * w * w
        ab[0, 1::2] = 2 / dz**2 - self.d + 3 * self.b * w * w + self.a * u * u
        ab[1, ::2] = 2 * self.a * u * w
        ab[2, :-2] = -1 / dz**2
        return eig_banded(
            ab, lower=True, eigvals_only=True, select="i", select_range=(0, 2)
        ).tolist()


def bubble(p, tol=3e-7, extra=16.0, steps=3200):
    """Direct collocation BVP. Trial logistic walls are initial guesses only."""
    if not (p.is_z2() and p.q == 0 and p.y < 0 and p.y_S < 0):
        raise ValueError("Z2 axis minima required")
    a, b, d, factor = scaled(p)
    frac = d / np.sqrt(b)
    wf = np.sqrt(d / b)
    if not (0 < frac < 1 and a * wf**2 > 1 and a > d):
        raise ValueError("require two local minima with broken phase lower")

    def solve(abc, mesh, initial, eps):
        aa, bb, dd = abc

        def ode(z, Y):
            u, up, w, wp = Y
            return np.array(
                [up, u * (-1 + u * u + aa * w * w), wp, w * (-dd + bb * w * w + aa * u * u)]
            )

        def bc(ya, yb):
            return np.array([ya[1], ya[3], yb[0], yb[2] - np.sqrt(dd / bb)])

        return solve_bvp(
            ode, bc, mesh, initial, S=np.diag([0.0, -2.0, 0.0, -2.0]), tol=eps, max_nodes=6000
        )

    # Start the solver with a smooth wall. For more distant parameter
    # choices continue in the quartics at fixed ratio of vacuum depths.
    def try_wall(stages, offset):
        center = 1.50 / (1 - frac) - 0.57 + offset
        mesh = np.linspace(0.0, center + extra, max(180, int(7 * (center + extra))))
        u = expit(-1.38 * (mesh - center))
        v = expit(1.93 * (mesh - center - 0.02))
        sol = None
        for f in np.linspace(0.0, 1.0, stages + 1) if stages else [1.0]:
            bb = 10.5 + f * (b - 10.5)
            aa = np.sqrt(bb) * (2.75 + f * (a / np.sqrt(b) - 2.75))
            dd = frac * np.sqrt(bb)
            w0 = np.sqrt(dd / bb)
            if sol is None:
                guess = np.array([u, -1.38 * u * (1 - u), w0 * v, 1.93 * w0 * v * (1 - v)])
            else:
                guess = sol.sol(mesh)
                guess[2:] *= w0 / guess[2, -1]
            sol = solve((aa, bb, dd), mesh, guess, tol if f == 1.0 else 3.0e-5)
            if not sol.success or sol.y[0, 0] < 0.4:
                return None
        return sol

    distant = b < 8.5 or b > 12.3 or abs(a / np.sqrt(b) - 2.75) > 0.16
    trials = [] if distant else [(0, 0.0)]
    trials += [(4, 0.0), (10, -0.08), (18, 0.08), (30, 0.0)]
    for stages, offset in trials:
        sol = try_wall(stages, offset)
        if sol is None:
            continue
        z = np.linspace(0.0, sol.x[-1], steps + 1)
        u, up, w, wp = sol.sol(z)
        if min(u.min(), w.min(), -up.max(), wp.min()) < -1e-5:
            continue

        def integ(f):
            return 4 * np.pi * factor * simpson(z * z * f, x=z)

        K = integ(0.5 * (up**2 + wp**2))
        V = integ(
            0.25 * u * u * (u * u - 2)
            + 0.25 * b * (w * w - wf * wf) ** 2
            + 0.5 * a * u * u * w * w
        )
        B = K + V
        if B <= 0 or abs(K + 3 * V) > 2e-5 * B:
            continue
        grad = np.array(
            [
                integ(0.5 * u * u * w * w),
                integ(0.25 * (w**4 - wf**4)),
                integ(-0.5 * (w * w - wf * wf)),
                B / factor,
            ]
        )
        return Bubble(
            float(B),
            float((K + 3 * V) / B),
            float(max(sol.rms_residuals)),
            a,
            b,
            d,
            z,
            u,
            w,
            grad,
        )
    raise RuntimeError(f"no converged monotone bounce, (a,b,d)={a, b, d}")


def slope_T(model, T, sol):
    # On shell, first variations from profile changes vanish.
    return float(sol.gradient @ difference(lambda t: scaled(matched(model, t)), T))


def temperature_at_fraction(model, Tc, fraction):
    def f(t):
        p = matched(model, t)
        return (p.y_S / p.y) * np.sqrt(p.x / p.x_S) - fraction

    return brentq(f, 84.0, Tc)


def find_nucleation(model, Tc, *, guess=None, target=TARGET):
    """Newton iteration from above on the high-T crossing. A failed solve
    raises; missing crossings are treated separately by action_scan().
    """
    if guess is None:
        guess = temperature_at_fraction(model, Tc, 0.82 if model.b4 < 0.8 else 0.85)
    t = guess
    for _ in range(18):
        sol = bubble(matched(model, t))
        deriv = slope_T(model, t, sol)
        if deriv <= 0.0:
            raise ValueError("left high-temperature branch; inspect action_scan")
        if abs(sol.B - target) < 2e-7:
            return t, sol
        t -= np.clip((sol.B - target) / deriv, -0.35 * (Tc - t), 8.0)
    raise RuntimeError("B(T)=target did not converge")


def action_scan(model, Tc, Tmin=25.0, n=51):
    """Numerical evidence on a finite interval, not an exclusion theorem."""
    upper = temperature_at_fraction(model, Tc, 0.88)
    records = []

    def sample(t):
        sol = bubble(matched(model, t), tol=1.0e-6)
        records.append([float(t), sol.B, slope_T(model, t, sol), sol.virial, sol.residual])
        return sol.B

    acts = [sample(t) for t in np.linspace(Tmin, upper, n)]
    i = int(np.argmin(acts))
    if i == 0 or i == n - 1:
        raise ValueError("minimum not bracketed")
    opt = minimize_scalar(
        sample,
        bounds=(records[i - 1][0], records[i + 1][0]),
        method="bounded",
        options=dict(xatol=0.0001),
    )
    fine = bubble(matched(model, opt.x), tol=1e-8, extra=21.0, steps=6400)
    return dict(
        columns=["T", "B", "dB_dT", "virial", "residual"],
        samples=sorted(records),
        T_min=opt.x,
        B_min=fine.B,
        min_radial=fine.eigenvalues(),
        min_virial=fine.virial,
        grid_n=n,
        min_residual=fine.residual,
    )


def history(model, Tn, sol, target=TARGET):
    """Metadata for a resolved crossing. No percolation prescription assumed."""
    cn = critical(model)
    mn = match_xsm_3d(model, Tn)
    p = mn["params"]
    slope = slope_T(model, Tn, sol)
    eig = sol.eigenvalues()
    if not (eig[0] < 0 < eig[1] and slope > 0 and abs(sol.B - target) < 0.0001):
        raise ValueError("failed radial or crossing test")

    def pressure(T):
        m = match_xsm_3d(model, T)
        return T * m["g3_sq"] ** 3 * delta_V(m["params"])

    alpha = (pressure(Tn) - Tn * difference(pressure, Tn) / 4) / (np.pi**2 / 30 * G_STAR * Tn**4)
    return dict(
        M_S=float(model.M_S),
        **cn,
        T_n=float(Tn),
        vn_over_Tn=strength(mn),
        x_Tn=p.x,
        y_Tn=p.y,
        x_S_Tn=p.x_S,
        yS_Tn=p.y_S,
        x_HS_Tn=p.x_HS,
        g3_sq_over_T_n=mn["g3_sq_over_T"],
        B=sol.B,
        bounce_virial=sol.virial,
        bounce_residual=sol.residual,
        radial_eigenvalues=eig,
        dB_dT=slope,
        beta_over_H=float(Tn * slope),
        alpha_n=float(alpha),
        mS_ew_over_2mW_Tn=float(np.sqrt(p.y_S / (-p.y / p.x) + p.x_HS / 2)),
    )
