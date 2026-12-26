"""Quadrature controls holding the 28-point replay's spatial tables fixed.

Check the integrands of all 11 old histories by Gauss-Legendre quadrature.
Also solve B=140 and W=1 for the F2 prescriptions with this same archived
profile mesh and rotational contraction, to isolate those changes from
temperature sampling. Only controls, never used to set updated bounds.
"""

from dataclasses import replace
import json
import numpy as np
import washout as w
from dr_xsm import XSM4D
from run_revision import DATA, OFF, write


def constant_eta(model, tn, table):
    """Legacy 28-point secant and integration in y versus resolved estimates.

    Keep the old sphaleron mesh. Converge the derivative at the endpoint
    separately from the Simpson integral in y.
    """
    temps = np.linspace(tn, 0.30 * tn, 28)
    _, s, y, *_ = w.integrands(model, temps, table=table)
    eta_old = tn * (y[0] - y[1]) / (temps[0] - temps[1])
    common = 2.0 * w.N_RHO * tn / w.hubble(tn)
    old = common * w.simpson(np.exp(-s[::-1]), x=y[::-1]) / eta_old
    t, _, _ = w.temperature_grid(tn, 1024)
    _, s, y, *_ = w.integrands(model, t, table=table)
    eta = tn * w.difference(lambda t: w.matched(model, t).y, tn, 0.001)
    eta_half = tn * w.difference(lambda t: w.matched(model, t).y, tn, 0.0005)
    by_n = {}
    for n in [128, 256, 512, 1024]:
        step = -(1024 // n)
        by_n[str(n)] = common * w.simpson(np.exp(-s[::step]), x=y[::step]) / eta
    if abs(eta_half / eta - 1) > 1.0e-7 or abs(by_n["512"] / by_n["1024"] - 1) > 1.0e-6:
        raise ValueError("check constant-eta quadrature")
    return dict(
        eta_secant=eta_old, W_28=old, eta=eta, eta_half=eta_half, W_by_intervals=by_n
    )


def main():
    table = w.profile_table(N=50, Nrot=60, regular_origin=False)
    controls = json.loads((DATA / "controls.json").read_text())["posted_Tn"]
    points = []
    for r in controls:
        pars = {k: r[k] for k in ("M_S", "a2", "b4", "mu_4d_factor")}
        model = XSM4D(**pars, mass_logs="off")
        gauss = w.gauss(model, r["T_n"], table=table)
        diff = max(abs(gauss[k] / r["W_grid_only"][k] - 1.0) for k in w.PRESCRIPTIONS)
        if diff > 1.0e-7:
            raise ValueError("check archived-profile quadrature")
        points.append(
            dict(
                **pars,
                T_n=r["T_n"],
                W_GL=gauss,
                max_relative=diff,
                constant_eta=constant_eta(model, r["T_n"], table),
            )
        )

    roots = []
    for key, mu, guess in [
        ("LO", np.pi, (214.94, 123.51)),
        ("Z1", np.pi, (214.37, 115.0)),
        ("Z1e-2", np.pi, (214.65, 120.0)),
        ("Z1e-4", np.pi, (214.96, 123.7)),
        ("HTL", np.pi, (214.44, 116.9)),
        ("Z1", 2 * np.pi, (214.015, 115.1)),
    ]:
        model = replace(OFF, mu_4d_factor=mu)
        k = dict(table=table, diagnostics=False)
        first = w.crossing(model, key, 1.0, guess, grid=512, **k)
        r = w.crossing(model, key, 1.0, (first["M_S"], first["T_n"]), grid="GL", **k)
        m = replace(model, M_S=r["M_S"])
        by_n = {
            str(n): w.washout(m, r["T_n"], n=n, table=table)[key]
            for n in [256, 512, 1024]
        }
        gl = w.gauss(m, r["T_n"], table=table)[key]
        coords = ("M_S", "T_c", "T_n", "vc_over_Tc", "vn_over_Tn")
        change = {q: r[q] - first[q] for q in coords}
        if (
            max(abs(v) for v in change.values()) > 1.0e-5
            or max(abs(v - 1) for v in [gl, by_n["512"], by_n["1024"]]) > 1.0e-7
        ):
            raise ValueError("check archived-profile threshold")
        print(key, mu, *[r[q] for q in coords], flush=True)
        roots.append(
            dict(
                mu_4d_factor=mu, **r, W_GL=gl, W_by_intervals=by_n, GL_minus_512=change
            )
        )
    write(
        "posted_grid",
        dict(
            scope="Old matching and spatial prescription. Revised two-field solver at roots.",
            posted_Tn=points,
            F2_unit_targets=roots,
        ),
    )


if __name__ == "__main__":
    main()
