"""Re-evaluate the original model inputs with the restored matching terms.

These checks keep the mass *input* fixed. The posted Tn is used only to
identify a history in the control file. Re-locate the action minimum from
its on-shell slope on an offset grid, independently of the action fit
in bounce_check.py. Only assign W if the high-temperature root is found.
"""

from __future__ import annotations

import json
from dataclasses import replace
import washout as w
import numpy as np
from scipy.optimize import brentq
from run_revision import DATA, F2, write
from dr_xsm import XSM4D
from two_step import critical, bubble, matched, slope_T, scaled, TARGET, difference, history


def refit(m, known_min=None):
    tc = critical(m)

    def depth(t):
        _, b, d, _ = scaled(matched(m, t))
        return d / np.sqrt(b)

    upper = brentq(lambda t: depth(t) - 0.85, 25.0, tc["T_c"])
    grid = np.linspace(25.0, upper, 22)

    def solve(t, tol=1.0e-6):
        sol = bubble(matched(m, t), tol=tol, extra=19.0)
        return sol.B, slope_T(m, t, sol)

    samples = [[float(t), *solve(t)] for t in grid]
    brackets = [(a[0], b[0]) for a, b in zip(samples, samples[1:]) if a[2] * b[2] < 0]
    if not (len(brackets) == 1 and samples[0][2] < 0 < samples[-1][2]):
        raise RuntimeError(f"inspect extrema for {m} {brackets}")
    lo, hi = brackets[0]
    t = brentq(lambda t: solve(t, 3.0e-8)[1], lo, hi, xtol=1.0e-7)
    s = bubble(matched(m, t), tol=1.0e-8, extra=22.0, steps=6400)
    fd = difference(lambda t: solve(t, 1.0e-8)[0], t, 0.002)
    if abs(fd) > 1.0e-4 or abs(slope_T(m, t, s)) > 1.0e-4:
        raise RuntimeError("inconsistent minimum")
    out = dict(
        model=m.__dict__,
        **tc,
        columns=["T", "B", "dB_dT"],
        samples=samples,
        T_min=t,
        B_min=s.B,
        dB_dT_at_min=slope_T(m, t, s),
        fd_dB_dT_at_min=fd,
        virial=s.virial,
        residual=s.residual,
    )
    if known_min is not None:
        out.update(delta_B_min=s.B - known_min["B_min"], delta_T_min=t - known_min["T_min"])
        if abs(out["delta_B_min"]) > 1.0e-5:
            raise RuntimeError("inconsistent minima on the two grids")
    if s.B > TARGET and min(row[1] for row in samples) > TARGET:
        out.update(status="no_crossing_resolved", T_n=None, W=None)
    else:
        # Bracket on the high-T side. This selects the same branch
        # as the on-shell Newton iteration in the main computation.
        if samples[-1][1] < TARGET:
            upper = brentq(lambda t: depth(t) - 0.89, upper, tc["T_c"])
        tn = brentq(lambda t: solve(t, 3.0e-7)[0] - TARGET, t, upper, xtol=1.0e-8)
        sol = bubble(matched(m, tn), tol=3.0e-7, extra=19.0)
        out.update(
            status="crossing",
            **history(m, tn, sol),
            **w.convergence(m, tn),
            sphaleron=w.sphaleron_check(m, tn),
        )
    print(
        m.M_S,
        m.mu_4d_factor,
        m.lambda3_over_T,
        m.mass_logs,
        tc["T_c"],
        t,
        s.B,
        out["T_n"],
        flush=True,
    )
    return out


def main():
    inputs = json.loads((DATA / "posted_inputs.json").read_text())["points"]
    grid = json.loads((DATA / "bounce_check.json").read_text())
    lookup = {replace(F2, M_S=r["M_S"]): r for r in grid}
    results = []
    for point in inputs:
        m = XSM4D(**{k: point[k] for k in ("M_S", "a2", "b4", "mu_4d_factor")})
        row = refit(m, lookup.get(m))
        results.append(dict(sample=point["sample"], **row))
    variations = {}
    for name, params in [
        ("leading", dict(mass_logs="leading")),
        ("Lambda3_half", dict(lambda3_over_T=0.5)),
        ("Lambda3_double", dict(lambda3_over_T=2.0)),
    ]:
        variations[name] = refit(replace(F2, M_S=215.0, **params))
    write("refit_inputs", dict(posted_models=results, mass_variants_215=variations))


if __name__ == "__main__":
    main()
