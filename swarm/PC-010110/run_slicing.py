#!/usr/bin/env python3
"""Gaussian normal coordinates for the 1D lapse well of PC-010110.

Distances and times are in units of L_c. This is a check using the specified
spacetime metric. It does not infer any geometry from entanglement.
"""

import json
from math import cos, exp
from pathlib import Path

from scipy.integrate import solve_ivp


def lapse(x):
    return 1.0 - 0.5 * exp(-0.5 * x * x)


def normal_at(label, tau):
    """Integrate the timelike geodesic leaving t=0, x=label at rest."""

    def rhs(s, y):
        t, x, ut, ux = y
        n = lapse(x)
        dn = 0.5 * x * exp(-0.5 * x * x)
        return ut, ux, -2 * dn * ut * ux / n, -n * dn * ut * ut

    init = [0.0, label, 1.0 / lapse(label), 0.0]
    sol = solve_ivp(rhs, (0, tau), init, method="DOP853", rtol=2e-13, atol=2e-15)
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol.y[:, -1]


def pullback(label, tau, step):
    """Differentiate in the initial label at fixed proper time."""
    t, x, ut, ux = normal_at(label, tau)
    t_X, x_X = (normal_at(label + step, tau)[:2] - normal_at(label - step, tau)[:2]) / (2 * step)
    n2 = lapse(x) ** 2
    return {
        "X": label,
        "tau": tau,
        "step": step,
        "t": float(t),
        "x": float(x),
        "g_tautau": float(ux**2 - n2 * ut**2),
        "g_tauX": float(ux * x_X - n2 * ut * t_X),
        "g_XX": float(x_X**2 - n2 * t_X**2),
    }


def main():
    tau = 0.5
    target = cos(tau) ** 2
    center, off_center = [], []
    for step in (0.04, 0.02, 0.01, 0.005, 0.0025):
        row = pullback(0.0, tau, step)
        row["abs_error"] = abs(row["g_XX"] - target)
        center.append(row)
        # At nonzero label the time derivative t_X contributes to the metric.
        other = pullback(0.5, tau, step)
        off_center.append(other)
        print(
            f"dX={step:.4f}  g_XX(0)={row['g_XX']:.10f}  "
            f"error={row['abs_error']:.3e}  "
            f"g_tauX(0.5)={other['g_tauX']:+.3e}"
        )

    assert center[-1]["abs_error"] < 2e-6
    assert abs(off_center[-1]["g_tauX"]) < 5e-6
    assert max(abs(row["g_tautau"] + 1) for row in center + off_center) < 1e-11
    for a, b in zip(center[:-1], center[1:], strict=True):
        assert 3.9 < a["abs_error"] / b["abs_error"] < 4.1
    result = {
        "units": "L_c=1, x_c=0",
        "static_h_xx": 1.0,
        "synchronous_center_exact": target,
        "center": center,
        "off_center": off_center,
    }
    print(f"exact g_XX(tau={tau}, X=0)={target:.12f}")
    path = Path(__file__).with_name("slicing_data.json")
    path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
