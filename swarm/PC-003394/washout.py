"""Endpoint-resolved cooling integrals on the tested s=0 sphaleron branch.

The unit-prefactor result and the old zero-mode ansatz are kept separate.
None of the constant multipliers here model a quantified uncertainty.
"""

from __future__ import annotations
import os

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

from dataclasses import replace
from functools import lru_cache
import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal
from scipy.optimize import root
from sphaleron_3d import (
    EFTParams,
    solve_sphaleron_cheb,
    _solve_N_rot,
    analyze_stability_and_zero_modes,
)
from dr_xsm import match_xsm_3d
from two_step import G_STAR, TARGET, matched, bubble, difference, history

M_PL = 1.22e19
N_RHO = 39.0 / 4
PRESCRIPTIONS = ("LO", "Z1", "Z1e-2", "Z1e-4", "HTL")
N_MAIN = 512


def hubble(T):
    return np.sqrt(4 * np.pi**3 * G_STAR / 45) * T**2 / M_PL


def conductivity_over_T(g2):
    """Original damping ansatz for the HTL example."""
    md = np.sqrt(11.0 / 6 * g2)
    gamma = 2 * g2 / np.pi
    for _ in range(25):
        gamma = (g2 / (2 * np.pi)) * (np.log(md / gamma) + 3.041)
    return md**2 / (3 * gamma)


def example_Z(res, N, R, regular_origin=True):
    # Defined directly in v_phi units, such that prefactor/T^4=Z*(v/T)^6.
    nt = np.sqrt((16 * res.E_YM + 8 * (res.E_COD + res.E_Skin)) / 6)
    nr = _solve_N_rot(
        res.xi, res.f, res.h, N_c=N, R_max=R,
        regular_origin=regular_origin, posted_integrand=not regular_origin
    )
    return float(nt**3 * (8 * np.pi**2) * nr**3)


@lru_cache(maxsize=4)
def profile_table(N=72, R=30.0, nodes=33, Nrot=None, regular_origin=True):
    """At q=0, s=0, E and Z depend only on x. Use co-located meshes
    for f,h and the rotational ODE. Reject extrapolation.
    """
    xs = np.linspace(0.25, 0.5, nodes)
    ez = []
    for x in xs:
        res = solve_sphaleron_cheb(EFTParams(x=x, y=-x), N=N, R_max=R, tol=1e-10)
        if abs(res.derrick_rel) > 1e-7 or res.res_norm > 1e-7:
            raise RuntimeError("failed sphaleron convergence check")
        ez.append([res.E_tot, example_Z(res, Nrot or N, R, regular_origin=regular_origin)])
    return CubicSpline(xs, ez, extrapolate=False)


def singlet_eigen(res, n=1000, R=20.0):
    """l=0 Dirichlet FD eigenvalue for xi*delta s, in (2mW)^2 units."""
    p = res.params
    z, dz = np.linspace(0.0, R, n + 1, retstep=True)
    # Spectral profile on the finite Chebyshev interval
    h = cheb_on_grid(res, z[1:-1])
    V = p.y_S / res.v_phi**2 + 0.5 * p.x_HS * h * h
    return float(
        eigh_tridiagonal(
            V + 2 / dz**2,
            -np.ones(n - 2) / dz**2,
            eigvals_only=True,
            select="i",
            select_range=(0, 0),
        )[0]
    )


def cheb_on_grid(res, z):
    """Barycentric interpolation specialized to ascending Lobatto nodes."""
    from scipy.interpolate import BarycentricInterpolator

    if np.max(z) > res.xi[-1] + 1.0e-10:
        raise ValueError("profile interval exceeded")
    weights = (-1.0) ** np.arange(len(res.xi))
    weights[[0, -1]] *= 0.5
    return BarycentricInterpolator(res.xi, res.h, wi=weights)(z)


def sphaleron_check(model, T):
    """Direct fine-grid solves, singlet seeds, radial stability and virial."""
    p = matched(model, T)
    u = np.sqrt(-p.y / p.x)
    E, Z = profile_table()(p.x)
    r = solve_sphaleron_cheb(p, N=96, R_max=36.0, tol=1.0e-10)
    Z2 = example_Z(r, 96, 36.0)
    eig = singlet_eigen(r)
    seeds = []
    for frac in (0.55, 1.0):
        r2 = solve_sphaleron_cheb(
            p, N=72, R_max=30.0, tol=1.0e-10, s_init_amp=frac * np.sqrt(-p.y_S / p.x_S) / u
        )
        seeds.append(
            dict(
                fraction=frac,
                s_max=float(max(abs(r2.s))),
                dE=r2.E_tot - r.E_tot,
                residual=r2.res_norm,
            )
        )
    stab = analyze_stability_and_zero_modes(r, n_fd=160, R_fd=20.0)
    if not (
        eig > 0
        and stab.n_neg_rad == 0
        and r.mu_d2E < 0
        and abs(r.derrick_rel) < 1e-7
        and abs(r.res_norm) < 1e-7
        and abs(E - r.E_tot) < 1e-7
        and abs(Z / Z2 - 1) < 1.0e-7
        and all(
            q["residual"] < 1.0e-7 and abs(q["dE"]) < 1.0e-7 and q["s_max"] < 1.0e-7
            for q in seeds
        )
    ):
        raise RuntimeError(f"check sphaleron branch at T={T}, {p}, {seeds}")
    return dict(
        T=T,
        E=r.E_tot,
        S=r.S_3D,
        Z=Z2,
        derrick=r.derrick_rel,
        residual=r.res_norm,
        dE_table=float(E - r.E_tot),
        rel_Z_table=float(Z / Z2 - 1),
        omega0_sq=eig,
        omega0_sq_fine=singlet_eigen(r, n=2000, R=25.0),
        n_neg_rad=stab.n_neg_rad,
        mu_d2E=r.mu_d2E,
        seeds=seeds,
    )


def integrands(model, temperatures, *, table=None):
    """Return columns dW/dT, S(T), y(T), x(T), and v/T for any ordering."""
    T = np.atleast_1d(temperatures).astype(float)
    values = []
    for t in T:
        m = match_xsm_3d(model, t)
        p = m["params"]
        values.append([p.x, p.y, p.y_S, p.x_S, p.x_HS, m["g3_sq_over_T"], m["g2_4d"]])
    x, y, ys, xs, xhs, g, g2 = np.array(values).T
    if not (
        np.all(y < 0)
        and np.all(ys < 0)
        and np.all(y * y / x > ys * ys / xs)
        and np.all(ys - 0.5 * xhs * y / x > 0)
    ):
        raise ValueError("cooling grid left the broken phase")
    E, Z = (profile_table() if table is None else table)(x).T
    if not np.isfinite(E + Z).all():
        raise ValueError("outside the sphaleron table")
    vp = np.sqrt(-y / x)
    vT = vp * np.sqrt(g)
    S = 4 * np.pi * vp * E
    F = 2 * N_RHO * np.exp(-S) / hubble(T)
    Fz = F * Z * vT**6
    Fhtl = Fz * g * g / conductivity_over_T(g2)
    F_all = np.stack([F, Fz, Fz * 0.01, Fz * 0.0001, Fhtl], axis=-1)
    return F_all, S, y, x, vT


def _asdict(vals):
    return {name: float(v) for name, v in zip(PRESCRIPTIONS, vals)}


def temperature_grid(Tn, n, floor_ratio=0.3):
    u = np.linspace(0.0, 1.0, n + 1)
    span = Tn - max(20.0, Tn * floor_ratio)
    return Tn - span * u * u, u, 2 * span * u


def washout(model, Tn, n=N_MAIN, floor_ratio=0.3, *, table=None):
    T, u, jac = temperature_grid(Tn, n, floor_ratio)
    F, *_ = integrands(model, T, table=table)
    return _asdict(simpson(jac[:, None] * F, x=u, axis=0))


def gauss(model, Tn, order=16, *, table=None):
    """Independent composite Gauss-Legendre integration directly in T."""
    z, w = np.polynomial.legendre.leggauss(order)
    span = Tn - max(20.0, 0.30 * Tn)
    edges = np.array([d for d in (0.0, 1.0, 3.0, 7.0, 15.0, 30.0) if d < span] + [span])
    half = np.diff(edges) * 0.5
    offset = edges[:-1, None] + half[:, None] * (z + 1)
    F, *_ = integrands(model, Tn - offset.ravel(), table=table)
    return _asdict((half[:, None] * w).ravel() @ F)


def convergence(model, Tn, fine=1024):
    T, u, jac = temperature_grid(Tn, fine)
    F, S, y, x, vT = integrands(model, T)
    by_n = {}
    for n in [32, 64, 128, 256, 512, 1024]:
        stride = fine // n
        by_n[str(n)] = _asdict(simpson((jac[:, None] * F)[::stride], x=u[::stride], axis=0))
    compare = gauss(model, Tn)
    ref = by_n[str(fine)]
    maxrel = max(
        abs(w[k] / ref[k] - 1) for k in PRESCRIPTIONS for w in [compare, by_n[str(N_MAIN)]]
    )
    if maxrel > 2.0e-6 or min(ref.values()) <= 0:
        raise ValueError(f"unresolved washout, max difference {maxrel}")
    # Constant-eta comparison uses a derivative at Tn and an independent
    # change of variable. Do not approximate eta by a 3 GeV secant.
    eta = Tn * difference(lambda t: matched(model, t).y, Tn, 0.001)
    const = 2 * N_RHO * Tn / (hubble(Tn) * eta) * simpson(np.exp(-S[::-1]), x=y[::-1])
    return dict(
        W=ref,
        W_by_intervals=by_n,
        W_GL=compare,
        max_rel_512_GL_vs_1024=maxrel,
        T_floor=T[-1],
        S3D_Tn=S[0],
        Gamma_LO_over_T4_n=float(np.exp(-S[0])),
        dW_dT_n=_asdict(F[0]),
        eta_y_n=eta,
        W_const_eta=float(const),
        ratio_const=float(const / ref["LO"]),
        x_range=[min(x), max(x)],
        e_fold_GeV=float(
            1.0 / difference(lambda t: np.log(integrands(model, t)[0][0, 0]), Tn, 0.005)
        ),
    )


def fixed_point(model, *, T_guess=None):
    from two_step import find_nucleation, critical

    t, b = find_nucleation(model, critical(model)["T_c"], guess=T_guess)
    return dict(
        **history(model, t, b), **convergence(model, t), sphaleron=sphaleron_check(model, t)
    )


def crossing(
    model,
    key,
    target,
    initial,
    *,
    grid=N_MAIN,
    b_target=TARGET,
    tol_b=3e-7,
    extra=16.0,
    table=None,
    diagnostics=True,
):
    """Solve B=target and log W=log target simultaneously in M,T.
    Every iterate evaluates a two-field BVP, with no coarse mass interpolation.
    """

    def fun(mt):
        M, T = map(float, mt)
        m = replace(model, M_S=M)
        sol = bubble(matched(m, T), tol=tol_b, extra=extra)
        W = gauss(m, T, table=table) if grid == "GL" else washout(m, T, n=grid, table=table)
        return np.array([(sol.B - b_target) / 10.0, np.log(W[key] / target)])

    result = root(fun, initial, options=dict(xtol=1.0e-10, eps=1.0e-12))
    M, T = map(float, result.x)
    if max(abs(fun([M, T]))) > 1.0e-6:
        raise RuntimeError(f"failed threshold solve: {result}")
    m = replace(model, M_S=M)
    sol = bubble(matched(m, T), tol=tol_b, extra=extra)
    r = history(m, T, sol, target=b_target)
    if diagnostics:
        r.update(convergence(m, T))
        r["sphaleron"] = sphaleron_check(m, T)
    return dict(key=key, target=target, **r)
