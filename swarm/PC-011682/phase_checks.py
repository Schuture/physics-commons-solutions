#!/usr/bin/env python3
"""Phase-dependence diagnostic for PC-011682.

Reproduces the review examples with the published IC19 solver,
including the original six-point statistic and a nested refinement.
No detector cut or BAU observations enter this diagnostic.
"""

import numpy as np

from revision_checks import yb_solve, IC19_HARDCODED, set_nufit
from window_reach import save


def spread(y):
    """Population standard deviation divided by the mean absolute value."""
    return dict(
        r=float(np.std(y) / np.mean(np.abs(y))),
        Y_min=float(min(y)),
        Y_max=float(max(y)),
        sign_change=bool(min(y) < 0 < max(y)),
    )


def test(M, U2, dM_eV, eta, n=24):
    assert n % 6 == 0
    mu = dM_eV / (M * 1e9)
    ys = [yb_solve("IH", M, mu, x, U2, eta) for x in np.linspace(0.0, np.pi, n, endpoint=False)]
    return dict(
        M_GeV=M,
        U2=U2,
        dM_eV=dM_eV,
        eta_rad=eta,
        six=spread(ys[:: n // 6]),
        refined=spread(ys),
        Y=ys,
    )


def main():
    set_nufit(IC19_HARDCODED)
    # Include the exact end points, pi/2 and points on either side of the dip.
    phases = sorted([k / 100.0 for k in range(135, 166)] + [np.pi / 2])
    rows = []
    for eta in phases:
        rows.append(test(1.0, 1.0e-7, 1.0e-4, eta))
    for m, u in [(0.5, 1.0e-7), (1.5, 3.0e-8)]:
        for eta in [1.35, np.pi / 2]:
            rows.append(test(m, u, 1.0e-4, eta))
    for r in rows:
        print(
            f"M={r['M_GeV']:.2f} U2={r['U2']:.1e} eta={r['eta_rad']:.6f} "
            f"r6={r['six']['r']:.5f} r24={r['refined']['r']:.5f} "
            f"sign_change_24={int(r['refined']['sign_change'])}"
        )
    flagged = [r for r in rows if r["M_GeV"] == 1.0 and 1.45 <= r["eta_rad"] <= 1.60]
    ranges = {
        lab: [min(r[lab]["r"] for r in flagged), max(r[lab]["r"] for r in flagged)]
        for lab in ("six", "refined")
    }
    print("1.45 to 1.60, sampled points", len(flagged), ranges)
    save(
        "phase_checks.json",
        dict(
            ordering="IH",
            inputs="IC19 primary",
            DeltaM_eV=1.0e-4,
            statistic="std(Y, ddof=0) / mean(abs(Y))",
            x_rad="x=j*pi/n, j=0,...,n-1. Y lists n=24. Six-point uses every fourth.",
            diagnostic_only=True,
            range_at_1GeV_eta_1p45_to_1p60=ranges,
            rows=rows,
        ),
    )


if __name__ == "__main__":
    main()
