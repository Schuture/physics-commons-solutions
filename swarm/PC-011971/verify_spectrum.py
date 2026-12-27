"""Test the reference frequencies and the optional mirror branch.

Use the same equations and Schwarzschild seeds as the production code,
but continue the 22 modes separately on a finer spin mesh, visiting
every catalog spin directly. This tests continuation, angular and radial
truncation, and interpolation together. It is a numerical consistency
check only.
"""
import json
from pathlib import Path

import numpy as np

from kerr_qnm import qnm_omega, _radial_cf_fast

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "results"
DEPTH, PAD = 800, 22


def trace(spins, n):
    previous = None
    table = {}
    mesh = sorted(set(spins).union(np.arange(0., max(spins), .0025)))
    for spin in mesh:
        omega = qnm_omega(2, 2, n, spin, n_cf=DEPTH, n_pad=PAD, guess=previous)
        assert omega.imag < 0 and omega.real > 0
        if previous is not None:
            assert abs(omega - previous) < .05, (n, spin, omega, previous)
        previous = omega
        if spin in spins:
            residual = abs(_radial_cf_fast(omega, 2, spin, 2, -2, n, n_cf=DEPTH, n_pad=PAD))
            table[spin] = (omega, float(residual))
    return table


def standalone_check(tests):
    """Compare the default helper with direct continuation at a=0.95.

    Preserve two examples of a converged but misidentified frequency
    from the old standalone step sizes. The waveform pipeline uses
    splines with a 0.005 spin step and never used those coarse steps.
    """
    a = .95
    out = {}
    for n, old_step in [(2, .05), (4, .03)]:
        old = None
        steps = int(np.ceil(a / old_step))
        for spin in np.linspace(0., a, steps+1)[1:]:
            if old is None:
                # Reproduce the initial Schwarzschild approximation.
                old = {2: .30105345-.47827698j, 4: .20751458-.94684489j}[n]
            old = qnm_omega(2, 2, n, spin, guess=old)
        new = qnm_omega(2, 2, n, a)
        fine = tests[n][a][0]
        assert abs(old-fine) > .05 and abs(new-fine) < 1.e-7
        out[str(n)] = {"old_max_step":old_step, "old":[old.real, old.imag],
                       "corrected":[new.real, new.imag], "fine":[fine.real, fine.imag],
                       "abs_change_vs_fine":abs(new-fine)}
    return out


def main():
    cat = json.loads((ROOT / "data" / "catalog_summary.json").read_text())
    scan = json.loads((OUT / "reference_ranges.json").read_text())
    spins = {row["chif"] for row in cat}
    tests = {n:trace(spins | {.95}, n) for n in range(6)}
    summaries = {}
    for row in cat:
        sid, chi = row["sid"], row["chif"]
        vals = {k:complex(*z) for k,z in scan[sid]["frequencies"].items()}
        assert all(z.imag < 0 for z in vals.values())
        assert vals["2,-2,0"].real < 0 < vals["2,2,0"].real
        gap = min(abs(z-w) for k,z in vals.items() for j,w in vals.items() if k != j)
        assert gap > .01
        rec = summaries[sid] = {"chi_f":chi, "min_complex_frequency_separation":gap}
        for n, sequence in tests.items():
            w, residual = sequence[chi]
            dw = abs(vals[f"2,2,{n}"]-w)
            assert dw < 2.e-6 and residual < 1.e-9, (n, chi, dw, residual)
            rec[str(n)] = {"omega":[w.real, w.imag], "abs_change":dw, "abs_cf":residual}
    # At the nominal zero node (slightly negative on some machines) the
    # old implementation could select the positive-frequency branch.
    mirror = []
    for a in (-1.e-12, float(np.linspace(-.25,.985,248)[50]), 0., 1.e-12, .7, .95):
        w = qnm_omega(2,-2,0,a)
        assert w.real < 0 and w.imag < 0
        assert abs(w+qnm_omega(2,2,0,-a).conjugate()) < 1.e-12
        mirror.append({"spin":a, "omega":[w.real, w.imag]})
    result = {"max_step":.0025, "cf_depth":DEPTH, "angular_padding":PAD,
              "max_abs_change":max(s[str(n)]["abs_change"] for s in summaries.values() for n in tests),
              "max_abs_cf":max(s[str(n)]["abs_cf"] for s in summaries.values() for n in tests),
              "standalone_at_0.95":standalone_check(tests),
              "mirror":mirror, "sims":summaries}
    (OUT/"spectrum_check.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
    print(len(summaries), "simulations. Maximum frequency change", result["max_abs_change"],
          "maximum CF residual", result["max_abs_cf"])


if __name__ == "__main__":
    main()
