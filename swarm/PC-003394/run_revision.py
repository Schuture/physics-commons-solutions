"""Reproduce the thermal histories, controls, crossings and convergence tests.

Usage: python3 run_revision.py [controls central thresholds variations checks]
All groups run by default. Quantities are in GeV or dimensionless.
"""

from __future__ import annotations
import json
from pathlib import Path
import sys
from dataclasses import replace
import washout as w
import numpy as np
from two_step import bubble, critical, matched, strength, difference, find_nucleation
from dr_xsm import C_B_OPT, XSM4D, match_xsm_3d

DATA = Path(__file__).resolve().parent / "data"
DATA.mkdir(exist_ok=True)
F2 = XSM4D(218.0, 2.0, 1.0, np.pi)
F1 = XSM4D(191.0, 1.5, 0.5, np.pi)
OFF = replace(F2, mass_logs="off")


def write(name, data):
    (DATA / (name + ".json")).write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print("saved", name, flush=True)


def old_grid(model, Tn, table, n=28):
    """Legacy quadrature only, for the before/after table."""
    T = np.linspace(0.30 * Tn, Tn, n)
    F, *_ = w.integrands(model, T, table=table)
    return w._asdict(w.simpson(F, x=T, axis=0))


def controls():
    points = json.loads((DATA / "posted_inputs.json").read_text())["points"]
    # Retain the posted mismatch of the two collocation meshes ONLY here.
    legacy = w.profile_table(N=50, Nrot=60, regular_origin=False)
    out = []
    for point in points:
        T = point["T_n"]
        m = XSM4D(**{k: point[k] for k in ("M_S", "a2", "b4", "mu_4d_factor")}, mass_logs="off")
        t, b = find_nucleation(m, critical(m)["T_c"], guess=T)
        now = w.convergence(m, T)
        row = dict(
            **point,
            **critical(m),
            vn_over_Tn=strength(match_xsm_3d(m, T)),
            W_28_replay=old_grid(m, T, legacy),
            B_at_posted_Tn=bubble(matched(m, T)).B,
            W_grid_only=w.washout(m, T, 1024, table=legacy),
            **now,
            redetermined_Tn=t,
            redetermined_B=b.B,
            W_redetermined=w.washout(m, t, 1024),
        )
        print(point["sample"], m.M_S, T, row["W_28_replay"]["LO"], now["W"]["LO"], flush=True)
        out.append(row)
    # Repeat the original coarse inter-mass log interpolation, ONLY to
    # distinguish it from solving both equations for M and T.
    a, b = [r for r in out if r["sample"] == "F2_fine"][:2]
    f = -np.log(a["W"]["LO"]) / np.log(b["W"]["LO"] / a["W"]["LO"])
    coarse = {k: a[k] + f * (b[k] - a[k]) for k in ("M_S", "vc_over_Tc", "vn_over_Tn")}
    write("controls", dict(posted_Tn=out, interpolated_LO_control=coarse))


def proxies(m, row):
    """Supplemental strength at the original frozen-beta proxy only."""
    T = row["T_n"]
    target = (
        4 * np.log(T / w.hubble(T))
        - 4 * np.log(row["beta_over_H"])
        + 1.5 * np.log(130 / (2 * np.pi))
        + np.log(8 * np.pi / 3)
    )
    tp, bp = find_nucleation(m, row["T_c"], guess=T, target=target)
    row["frozen_beta_proxy"] = dict(
        T_p=tp, vp_over_Tp=strength(match_xsm_3d(m, tp)), target=target, B=bp.B, virial=bp.virial
    )


def central():
    out = {}
    for label, model, masses in [
        ("F2", F2, (216.0, 216.5, 217.0, 217.5, 218.0, 218.1, 218.5, 219.0)),
        ("F1", F1, (190.0, 191.0, 192.0)),
        ("control_F2", OFF, (214.2, 214.5, 214.0 + 2.0 / 3.0, 215.0, 215.5)),
    ]:
        rows = []
        for M in masses:
            m = replace(model, M_S=M)
            row = w.fixed_point(m)
            if row["beta_over_H"] > 350:
                proxies(m, row)
            rows.append(row)
            print(label, M, row["T_c"], row["T_n"], row["W"]["LO"], flush=True)
        out[label] = rows
    write("central", out)


def threshold_row(m, k, target, ini):
    r = w.crossing(m, k, target, ini)
    proxies(replace(m, M_S=r["M_S"]), r)
    if abs(r["W"][k] / target - 1) > 2.0e-6:
        raise RuntimeError("root did not reproduce on fine grid")
    print(
        k,
        target,
        "M, Tc, Tn, vc/Tc, vn/Tn",
        *[round(r[q], 7) for q in ("M_S", "T_c", "T_n", "vc_over_Tc", "vn_over_Tn")],
        flush=True,
    )
    return r


def thresholds():
    out = {}
    for label, m, guesses in [
        (
            "F2",
            F2,
            [(218.03, 124.42), (217.0, 115.7), (217.54, 120.6), (218.06, 124.6), (217.22, 118.0)],
        ),
        (
            "control_F2",
            OFF,
            [
                (214.94, 123.51),
                (214.37, 115.0),
                (214.65, 120.0),
                (214.96, 123.7),
                (214.44, 116.9),
            ],
        ),
        (
            "F1",
            F1,
            [(190.95, 128.6), (190.22, 120.0), (190.6, 125.0), (190.98, 128.9), (190.38, 122.0)],
        ),
    ]:
        print("==", label, flush=True)
        rows = [threshold_row(m, k, 1.0, ini) for k, ini in zip(w.PRESCRIPTIONS, guesses)]
        out[label] = rows
    # Other illustrated tolerances on the F2 curve only. Z coefficient and
    # washout tolerance enter solely through their ratio.
    out["other_tolerances_F2"] = [
        threshold_row(F2, k, t, ini)
        for k, t, ini in [
            ("LO", 0.1, (217.78, 122.6)),
            ("LO", 10.0, (218.3, 126.2)),
            ("LO", 100.0, (218.6, 128.1)),
            ("Z1e-2", 10.0, (217.75, 122.4)),
            ("Z1e-4", 10.0, (218.4, 126.9)),
            ("Z1e-4", 100.0, (218.75, 129.1)),
            ("HTL", 10.0, (217.48, 120.3)),
            ("HTL", 100.0, (217.69, 121.9)),
        ]
    ]
    write("thresholds", out)


def variations():
    out = []
    cases = [
        ("leading", replace(F2, mass_logs="leading"), (217.34, 124.2)),
        ("Lambda3_half", replace(F2, lambda3_over_T=0.5), (220.88, 125.5)),
        ("Lambda3_double", replace(F2, lambda3_over_T=2.0), (215.26, 123.3)),
        ("mu_half", replace(F2, mu_4d_factor=np.pi / 2), (218.1, 125.2)),
        ("mu_double", replace(F2, mu_4d_factor=2 * np.pi), (217.83, 124.5)),
        ("mu_Lb_zero", replace(F2, mu_4d_factor=C_B_OPT), (217.8, 124.4)),
    ]
    for name, m, guess in cases:
        c215 = critical(replace(m, M_S=215.0))
        print(name, "215", c215["T_c"], c215["vc_over_Tc"], flush=True)
        row = threshold_row(m, "LO", 1.0, guess)
        out.append(
            dict(
                name=name,
                model=replace(m, M_S=row["M_S"]).__dict__,
                critical_215=c215,
                crossing=row,
            )
        )
    extra = {}
    for label, m, guess in [("F2", F2, (216.9, 115.3)), ("control_F2", OFF, (214.02, 115.2))]:
        extra[label] = threshold_row(replace(m, mu_4d_factor=2 * np.pi), "Z1", 1.0, guess)
    write("variations", dict(variations=out, Z1_at_mu_double=extra))


def checks():
    out = {}
    for label, m, ini in [("F2", F2, (218.03, 124.42)), ("control_F2", OFF, (214.94, 123.51))]:
        roots = []
        for grid, tol, extra, table in [
            (32, 3.0e-7, 16, None),
            (64, 3.0e-7, 16, None),
            (128, 3.0e-7, 16, None),
            (256, 3.0e-7, 16, None),
            (512, 3.0e-7, 16, None),
            (1024, 3.0e-7, 16, None),
            ("GL", 1.0e-8, 22, w.profile_table(96, 36.0, 65)),
        ]:
            r = w.crossing(
                m,
                "LO",
                1.0,
                ini,
                grid=grid,
                tol_b=tol,
                extra=extra,
                table=table,
                diagnostics=False,
            )
            print(label, grid, r["M_S"], r["T_n"], r["vc_over_Tc"], r["vn_over_Tn"], flush=True)
            roots.append(dict(grid=grid, tol_b=tol, extra=extra, **r))
        r = roots[-1]
        ms = replace(m, M_S=r["M_S"])
        tn = r["T_n"]
        check = []
        for d in [-0.02, -0.002, 0.0, 0.002, 0.02]:
            md = replace(ms, M_S=ms.M_S + d)
            td, bd = find_nucleation(md, critical(md)["T_c"], guess=tn)
            check.append(
                dict(
                    M_S=md.M_S,
                    T_n=td,
                    B=bd.B,
                    W=w.gauss(md, td),
                    vn_over_Tn=strength(match_xsm_3d(md, td)),
                    vc_over_Tc=critical(md)["vc_over_Tc"],
                )
            )
        # Independent FD for the action derivative, spatial and endpoint checks.
        dB = difference(lambda t: bubble(matched(ms, t), tol=1.0e-8).B, tn, 0.002)
        cutoffs = {
            str(c): w.washout(ms, tn, n=1024, floor_ratio=c)
            for c in (0.2, 0.3, 0.5, 0.7, 0.8, 0.9)
        }
        fractions = {}
        for d in (0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0):
            fractions[str(d)] = (
                w.washout(ms, tn, n=512, floor_ratio=(tn - d) / tn)["LO"] / cutoffs["0.3"]["LO"]
            )
        stability = [w.sphaleron_check(ms, tn * f) for f in [0.30, 0.50, 0.70, 0.85, 0.95, 1.0]]
        out[label] = dict(
            roots=roots,
            side_checks=check,
            fd_dB_dT=dB,
            cutoff_check=cutoffs,
            fraction_from_last_GeV=fractions,
            stability=stability,
        )
    write("checks", out)


if __name__ == "__main__":
    jobs = dict(
        controls=controls,
        central=central,
        thresholds=thresholds,
        variations=variations,
        checks=checks,
    )
    for arg in sys.argv[1:] or jobs:
        jobs[arg]()
