"""High-T continuation checks and a form bound on the singlet Hessian."""

from dataclasses import replace
import json
from run_revision import DATA, F2, write
import numpy as np
from two_step import temperature_at_fraction, bubble, matched, scaled, slope_T
from sphaleron_3d import solve_sphaleron_cheb
from washout import cheb_on_grid
from scipy.integrate import simpson
from radial_bound import certificate


def near_coexistence(m, tc):
    extra = []
    for f in (0.89, 0.90, 0.91):
        T = temperature_at_fraction(m, tc, f)
        p = matched(m, T)
        s = bubble(p, tol=1.0e-6)
        if slope_T(m, T, s) <= 0:
            raise RuntimeError("check upper branch")
        extra.append(
            dict(p=f, T=T, B=s.B, dB_dT=slope_T(m, T, s), virial=s.virial, residual=s.residual)
        )
    # The rational certificate applies wherever the inequalities hold.
    # Here we test the matching trajectory on a finite high-T grid.
    T = np.linspace(T, tc, 101)
    vals = []
    for t in T:
        a, b, d, scale = scaled(matched(m, t))
        vals.append([d / np.sqrt(b), a / np.sqrt(b), scale])
    p, k, scale = np.array(vals).T
    if not (
        min(np.diff(p)) > 0
        and abs(p[0] - 0.91) < 1.0e-9
        and abs(p[-1] - 1) < 1.0e-9
        and min(k) > 2.6
        and min(scale) > 2.15
    ):
        raise RuntimeError("outside the box")
    return dict(
        M_S=m.M_S,
        extra=extra,
        grid_start=T[0],
        grid_end=T[-1],
        n=len(T),
        p_range=[min(p), max(p)],
        min_k=min(k),
        min_scale=min(scale),
        min_increment_p=min(np.diff(p)),
    )


def singlet_form_check(m, Tn):
    """Numerically test int xi V_- dxi < 1 on a separate cooling mesh.
    The integral criterion implies positivity even on the half-line.
    """
    rows = []
    for f in np.linspace(0.3, 1.0, 33):
        p = matched(m, f * Tn)
        res = solve_sphaleron_cheb(p, N=80, R_max=30.0, tol=1.0e-10)
        xi = np.linspace(0.0, 30.0, 3201)
        h = cheb_on_grid(res, xi)
        potential = p.y_S / res.v_phi**2 + 0.5 * p.x_HS * h * h
        weighted = xi * np.maximum(-potential, 0.0)
        test = simpson(weighted, x=xi)
        half = simpson(weighted[::2], x=xi[::2])
        if max(test, half) >= 1 or min(potential[xi > 10.0]) < 0.0:
            raise RuntimeError("check the singlet stability separately")
        rows.append([float(f * Tn), float(test), float(half)])
    return dict(
        M_S=m.M_S,
        columns=["T", "integral_3200", "integral_1600"],
        rows=rows,
        maximum=max(row[1] for row in rows),
    )


def phase_check(m, tc, tn):
    """Check the ordering of the phases in the tree thermal history.

    At the mixed stationary point the determinant of the two-field
    Hessian is (4*x*x_S - x_HS**2) * phi**2 * sigma**2. A strictly
    negative value eliminates it as a competing minimum.
    """
    from dr_xsm import match_xsm_3d
    from scipy.optimize import brentq

    tree = m.check_t0_viability()
    if not tree["two_step_tree_allowed"]:
        raise RuntimeError("input tree-level check")
    ts = brentq(lambda t: matched(m, t).y_S, tc, 200.0)
    th = brentq(lambda t: matched(m, t).y, tc, 200.0)
    if not ts > th > tc > tn:
        raise RuntimeError("unexpected order of mass zeros")
    samples = np.linspace(tn, ts, 129)
    curvatures = []
    for t in samples:
        p = matched(m, t)
        barrier = p.x_HS / (2 * np.sqrt(p.x * p.x_S))
        gap = p.y / np.sqrt(p.x) - p.y_S / np.sqrt(p.x_S)
        higgs_curvature = p.y - 0.5 * p.x_HS * p.y_S / p.x_S
        if barrier <= 1 or (t - tc) * gap < -1.0e-10 or higgs_curvature <= 0:
            raise RuntimeError("check competing extrema or curvature")
        curvatures.append(higgs_curvature)
    at_n = match_xsm_3d(m, tn)
    return dict(
        M_S=m.M_S,
        tree=tree,
        T_yS_zero=ts,
        T_y_zero=th,
        T_c=tc,
        T_n=tn,
        sample_count=len(samples),
        min_higgs_curvature_singlet=min(curvatures),
        higgs_curvature_singlet_at_Tn=curvatures[0],
        running_at_Tn={k: at_n[k] for k in ("a2_4d", "b4_4d", "lam_4d", "g2_4d")},
    )


def run():
    s, b = certificate()
    grid = json.loads((DATA / "bounce_check.json").read_text())
    checks = [near_coexistence(replace(F2, M_S=r["M_S"]), r["T_c"]) for r in grid]
    r = json.loads((DATA / "thresholds.json").read_text())["F2"][0]
    singlet = singlet_form_check(replace(F2, M_S=r["M_S"]), r["T_n"])
    write(
        "branch_checks",
        dict(
            tension_lower=float(s),
            action_lower=float(b),
            hot_checks=checks,
            singlet=singlet,
            phases=phase_check(replace(F2, M_S=r["M_S"]), r["T_c"], r["T_n"]),
        ),
    )


if __name__ == "__main__":
    run()
