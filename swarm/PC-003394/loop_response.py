"""Isolate the S-S block and test the size of its on-shell one-loop terms.

epsilon multiplies 1/2 Tr log(-nabla^2+V_SS). Derivatives at epsilon=0
only. The Higgs-singlet mixing remainder of the bubble determinant and
other fluctuations are not included. No extrapolation to epsilon=1.
"""

from __future__ import annotations

from dataclasses import replace
import json
import washout as w
from run_revision import DATA, F2, OFF, write
import numpy as np
from dr_xsm import match_xsm_3d
from two_step import (
    difference,
    matched,
    bubble,
    critical,
    delta_V,
    strength,
    slope_T,
    scaled,
    find_nucleation,
)
from singlet_loop import sphaleron_det, bubble_det
from scipy.integrate import simpson
from scipy.interpolate import BarycentricInterpolator, CubicSpline
from scipy.optimize import brentq


def homogeneous(p):
    """SS block of the uniform 3D free energy; shifts at fixed T and M."""
    v = np.sqrt(-p.y / p.x)
    s = np.sqrt(-p.y_S / p.x_S)
    me = np.sqrt(p.y_S + 0.5 * p.x_HS * v * v)
    mf = np.sqrt(-2 * p.y_S)
    return dict(
        v=v,
        s=s,
        me=me,
        mf=mf,
        deltaV1=(me**3 - mf**3) / (12 * np.pi),
        dv_over_v=p.x_HS * me / (16 * np.pi * (-p.y)),
        ds_over_s=3 * p.x_S / (4 * np.pi * mf),
    )


def response_at_Tc(m, Tc):
    axes = homogeneous(matched(m, Tc))
    slope = difference(lambda T: delta_V(matched(m, T)), Tc, 0.0005)
    dTc = -axes["deltaV1"] / slope
    return dict(**axes, dTc=dTc, free_slope=slope)


def det_convergence(m, T):
    p = matched(m, T)
    b = bubble(p, tol=1.0e-8, steps=6400)
    seq = []
    for N, R, n, L in [
        (72, 24.0, 1200, 64),
        (96, 30.0, 2400, 128),
        (96, 30.0, 4800, 128),
        (96, 30.0, 4800, 256),
        (112, 36.0, 5760, 256),
    ]:
        sph = sphaleron_det(p, N=N, R=R, intervals=n, L=L, legacy=(L == 64))
        bdet = bubble_det(b, intervals=n, L=L)
        seq.append(dict(sph=sph, bubble=bdet))
    s1, s2 = seq[-2:]
    if (
        abs(s1["sph"]["D"] - s2["sph"]["D"]) > 1.0e-4
        or abs(seq[-3]["bubble"]["D"] - s2["bubble"]["D"]) > 0.002
    ):
        raise RuntimeError("determinant cutoff tests")
    return dict(M_S=m.M_S, T=T, mass_logs=m.mass_logs, B=b.B, series=seq)


def weighted_D(m, Tn, n=32):
    """Interpolate the smooth log determinant only. Integrate with the
    rapidly varying LO rate on the same resolved grid as in run_revision.
    Return both the linear term and a fixed-background diagnostic.
    """
    T, u, jac = w.temperature_grid(Tn, 1024)
    F = w.integrands(m, T)[0][:, 0]
    r = np.cos(np.pi * np.arange(n + 1) / n)
    knots = (T[0] + T[-1]) / 2 + r * (T[0] - T[-1]) / 2
    D = np.array(
        [sphaleron_det(matched(m, t), N=96, R=30.0, intervals=2400, L=128)["D"] for t in knots]
    )

    def integrate(stride):
        wt = (-1.0) ** np.arange(n // stride + 1)
        wt[[0, -1]] *= 0.5
        D_T = BarycentricInterpolator(knots[::stride], D[::stride], wi=wt)(T)
        W = simpson(jac * F, x=u)
        return dict(
            mean_D=simpson(jac * F * D_T, x=u) / W,
            mean_exp_minus_D=simpson(jac * F * np.exp(-D_T), x=u) / W,
        )

    ans = integrate(1)
    half = integrate(2)
    if abs(ans["mean_D"] - half["mean_D"]) > 0.0005:
        raise RuntimeError("refine D(T) mesh")
    return dict(**ans, half=half, T=knots.tolist(), D=D.tolist())


def sensitivity(m, T, det, is_crossing=False):
    M = m.M_S
    tc = critical(m)["T_c"]
    p = matched(m, T)
    b = bubble(p, tol=1.0e-8, steps=6400)
    df = det["series"][-1]
    at_c = response_at_Tc(m, tc)
    at_n = homogeneous(p)
    dTc = at_c["dTc"]
    Bt = slope_T(m, T, b)
    dTn = -df["bubble"]["D"] / Bt
    vT = lambda mdl, t: strength(match_xsm_3d(mdl, t))

    def local_shift(t, dt, axis):
        return vT(m, t) * axis["dv_over_v"] + difference(lambda z: vT(m, z), t, 0.0005) * dt

    out = dict(
        M_S=M,
        mass_logs=m.mass_logs,
        T_c=tc,
        T_n=T,
        B=b.B,
        D_sph=df["sph"]["D"],
        D_bubble_SS=df["bubble"]["D"],
        dB_dT=Bt,
        axes_at_Tc=at_c,
        axes_at_Tn=at_n,
        dTc=dTc,
        dTn=dTn,
        dvcTc=local_shift(tc, dTc, at_c),
        dvnTn=local_shift(T, dTn, at_n),
    )
    if not is_crossing:
        return out
    # At a threshold include both the explicit rate change and moving endpoints.
    weighted = weighted_D(m, T)
    W = w.washout(m, T, 1024)["LO"]
    F = w.integrands(m, [T, 0.3 * T])[0][:, 0]
    log_Wt = (F[0] - 0.3 * F[1]) / W
    dlogW = -weighted["mean_D"] + log_Wt * dTn

    # Differentiate along the tree B(T,M)=140 curve.
    def dM(f):
        return difference(lambda z: f(replace(m, M_S=z)), M, 0.0005)

    n_slope = -(b.gradient @ dM(lambda z: scaled(matched(z, T)))) / Bt
    c_slope = dM(lambda z: critical(z)["T_c"])
    dlogW_dM = dM(lambda z: np.log(w.washout(z, T, 512)["LO"])) + log_Wt * n_slope
    dMstar = -dlogW / dlogW_dM
    dc = dTc + c_slope * dMstar
    dn = dTn + n_slope * dMstar
    out["crossing_derivatives"] = dict(
        weighted_D=weighted,
        dlogW_dTn=log_Wt,
        dlogW_fixed_M=dlogW,
        dlogW_dM_along_B=dlogW_dM,
        dTn_dM=n_slope,
        dTc_dM=c_slope,
        dM=dMstar,
        dTc=dc,
        dTn=dn,
        dvcTc=local_shift(tc, dc, at_c) + dM(lambda z: vT(z, tc)) * dMstar,
        dvnTn=local_shift(T, dn, at_n) + dM(lambda z: vT(z, T)) * dMstar,
    )
    return out


def axis_check(m, T, eps):
    """Small-epsilon check of the homogeneous shifts by re-minimization."""
    p = matched(m, T)
    ax = homogeneous(p)
    v0, s0 = ax["v"], ax["s"]
    me = lambda v: np.sqrt(p.y_S + 0.5 * p.x_HS * v**2)
    mf = lambda s: np.sqrt(p.y_S + 3 * p.x_S * s**2)
    v = brentq(
        lambda x: p.y + p.x * x**2 - eps * p.x_HS * me(x) / (8 * np.pi), 0.95 * v0, 1.05 * v0
    )
    s = brentq(
        lambda x: p.y_S + p.x_S * x**2 - eps * 3 * p.x_S * mf(x) / (4 * np.pi),
        0.95 * s0,
        1.05 * s0,
    )
    gap = p.V_hat(0.0, s) - p.V_hat(v, 0.0) + eps * (me(v) ** 3 - mf(s) ** 3) / (12 * np.pi)
    return gap, v * np.sqrt(match_xsm_3d(m, T)["g3_sq_over_T"]), s


def check_derivatives(m, r, eps=0.0001):
    """Difference check, retaining only first-order inputs. The values of
    D_b and D_sph(T) at the expansion mass suffice for a first derivative.
    They are frozen in these tests. Never used to produce a finite-loop bound.
    """
    cr = r["crossing_derivatives"]
    d = cr["weighted_D"]
    D = CubicSpline(np.array(d["T"])[::-1], np.array(d["D"])[::-1])
    tc, tn = r["T_c"], r["T_n"]

    def solve(m, eps):
        t0 = brentq(lambda t: axis_check(m, t, eps)[0], tc - 0.2, tc + 0.2)
        t1, b = find_nucleation(m, t0, guess=tn, target=140 - eps * r["D_bubble_SS"])
        T, u, jac = w.temperature_grid(t1, 512)
        F = w.integrands(m, T)[0][:, 0]
        W = simpson(jac * F * np.exp(-eps * D(T)), x=u)
        return np.array([np.log(W), t0, t1, axis_check(m, t0, eps)[1], axis_check(m, t1, eps)[1]])

    fixed = (solve(m, eps) - solve(m, -eps)) / (2 * eps)

    def shift(e):
        M = brentq(
            lambda x: solve(replace(m, M_S=x), e)[0], m.M_S - 0.004, m.M_S + 0.004, xtol=1.0e-10
        )
        return np.r_[M, solve(replace(m, M_S=M), e)[1:]]

    move = (shift(eps) - shift(-eps)) / (2 * eps)
    expected = np.array([cr["dM"], cr["dTc"], cr["dTn"], cr["dvcTc"], cr["dvnTn"]])
    expected_fixed = np.array([cr["dlogW_fixed_M"], r["dTc"], r["dTn"], r["dvcTc"], r["dvnTn"]])
    axes = []
    for T, axis in [(tc, r["axes_at_Tc"]), (tn, r["axes_at_Tn"])]:

        def ratio(e):
            return np.array(axis_check(m, T, e)[1:])

        factors = (ratio(eps) - ratio(-eps)) / (2 * eps * ratio(0.0))
        if max(abs(factors - [axis["dv_over_v"], axis["ds_over_s"]])) > 1.0e-6:
            raise RuntimeError("minimum response check")
        axes.append(dict(T=T, dv_over_v=factors[0], ds_over_s=factors[1]))
    if max(abs(move - expected)) > 0.0001 or max(abs(fixed - expected_fixed)) > 0.0001:
        raise RuntimeError("threshold response check")
    return dict(
        eps=eps,
        fixed_M_columns=["dlogW", "dTc", "dTn", "dvcTc", "dvnTn"],
        fixed_M=fixed.tolist(),
        predicted_fixed_M=expected_fixed.tolist(),
        axes=axes,
        crossing_columns=["dM", "dTc", "dTn", "dvcTc", "dvnTn"],
        crossing=move.tolist(),
        predicted=expected.tolist(),
    )


def run():
    ctrls = json.loads((DATA / "controls.json").read_text())["posted_Tn"]
    thresholds = json.loads((DATA / "thresholds.json").read_text())
    results = {}
    for i in [0, 1, 2]:
        p = ctrls[i]
        model = replace(OFF, M_S=p["M_S"])
        det = det_convergence(model, p["T_n"])
        # The posted Tn is kept fixed in these diagnostic GY comparisons.
        # The local shift in T_n, in contrast, requires an actual B=140 root.
        tn = p["redetermined_Tn"]
        point = matched(model, tn)
        new = dict(
            sph=sphaleron_det(point, intervals=4800, L=256),
            bubble=bubble_det(bubble(point, tol=1.0e-8, steps=6400), intervals=4800, L=256),
        )
        det["response_at_resolved_root"] = sensitivity(model, tn, {"series": [new]})
        results["posted_" + str(p["M_S"])] = det
        print(model.M_S, "fixed T_n", det["series"][-1]["sph"]["D"], flush=True)
    for label, base in [("F2", F2), ("control_F2", OFF)]:
        r = thresholds[label][0]
        model = replace(base, M_S=r["M_S"])
        det = det_convergence(model, r["T_n"])
        response = sensitivity(model, r["T_n"], det, True)
        check = check_derivatives(model, response)
        results[label] = dict(det=det, linear_response=response, check=check)
        print(
            label,
            response["D_sph"],
            response["D_bubble_SS"],
            response["dTc"],
            response["dTn"],
            check,
            flush=True,
        )
    write("singlet_loop", results)


if __name__ == "__main__":
    run()
