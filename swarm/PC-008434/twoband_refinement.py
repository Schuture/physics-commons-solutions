#!/usr/bin/env python3
"""Time and momentum refinement of the stored elliptical fit in Section 4.

The original n_t harmonics use the left-endpoint DFT. Sampling the final
time as well gives a trapezoidal comparison with the very same propagator.
An optional change of the fitted parameters is recorded separately and
is never used for the fixed-parameter convergence table.
"""
import json
from pathlib import Path

import numpy as np

import twoband_exact_match as fit

OMEGA, CYCLES, HARMONICS = 0.6, 4, 6


def sample_harmonics(jx, jy):
    """Return the original DFT and trapezoidal integral in the same order."""
    left = fit.harmonics_from_j(jx[:-1], jy[:-1], CYCLES, HARMONICS)
    # At both endpoints all harmonic exponential factors equal 1.
    delta = np.tile([jx[-1]-jx[0], 0., jy[-1]-jy[0], 0.], HARMONICS)
    return np.stack([left, left + delta / (2*(len(jx)-1))])


class Grid:
    def __init__(self, pairs, nk, nt):
        self.nk, self.nt = nk, nt
        t = np.linspace(0., 2*np.pi*CYCLES/OMEGA, nt+1)
        envelope = np.sin(OMEGA*t/(2*CYCLES))**2
        self.drive = (1.2*np.sin(OMEGA*t)*envelope,
                      0.6*np.cos(OMEGA*t)*envelope, t[1])
        k = np.linspace(-np.pi, np.pi, nk, endpoint=False)
        x, y = (m.ravel() for m in np.meshgrid(k, k, indexing='ij'))
        self.target = sample_harmonics(*fit._propagate_qwz(x, y, *self.drive, 1.))
        self.ktab = fit.precompute_k_tables(pairs, x, y)

    def residual(self, p):
        jx, jy = fit._propagate_sphere(p[3:].reshape(-1, 2, 3), p[:3],
                                       *self.ktab, *self.drive)
        return sample_harmonics(jx, jy) - self.target

    def statistics(self, residual):
        row = {"nk": self.nk, "nt": self.nt}
        for method, r, t in zip(("left", "trapezoid"), residual, self.target):
            components = np.linalg.norm(r.reshape(-1, 2), axis=1)
            scale = np.linalg.norm(t.reshape(-1, 2), axis=1)
            row[method] = {
                "relative_l2": float(np.linalg.norm(r)/np.linalg.norm(t)),
                "max_relative_complex_component": float(np.max(components/scale)),
            }
        print(row, flush=True)
        return row


def refit(pairs, p0):
    """Restore agreement on a finer finite grid using a fixed approximate Jacobian."""
    coarse = Grid(pairs, nk=48, nt=320)
    h = 1e-6
    r0 = coarse.residual(p0)[0]
    jac = np.column_stack([(coarse.residual(p0 + h*direction)[0] - r0)/h
                           for direction in np.eye(len(p0))])
    inverse = np.linalg.pinv(jac)
    fine = Grid(pairs, nk=96, nt=1280)
    p = p0.copy()
    history = []
    for _ in range(15):
        r = fine.residual(p)
        stats = fine.statistics(r)
        history.append(stats["left"]["relative_l2"])
        if history[-1] < 1e-10:
            break
        if len(history) < 15:
            p -= inverse @ r[0]
    out = {
        "fit": stats, "left_relative_l2_history": history,
        "max_absolute_parameter_change": float(np.max(np.abs(p-p0))),
        "offsets": p[:3].tolist(), "params_3d": p[3:].reshape(-1, 2, 3).tolist(),
        "pairs": pairs, "checks_without_further_refitting": [],
    }
    for nt in [1280, 2560]:
        check = Grid(pairs, nk=128, nt=nt)
        out["checks_without_further_refitting"].append(check.statistics(check.residual(p)))
    return out


def main():
    source = Path("twoband_exact_match_data.json")
    case = json.loads(source.read_text())["case2_ellip"]
    pairs = case["pairs"]
    p0 = np.r_[case["offsets"], np.ravel(case["params_3d"])]
    print("Refit of stored case2_ellip at nt=1280")
    result = {"source": source.name, "case": "case2_ellip", "refit": refit(pairs, p0)}
    rows = []
    print("Stored parameters, no refitting")
    for nk, nt in [(96, 320), (128, 320), (128, 640), (128, 1280),
                   (128, 2560), (128, 5120), (160, 5120)]:
        grid = Grid(pairs, nk, nt)
        rows.append(grid.statistics(grid.residual(p0)))
    result["stored_parameter_checks"] = rows
    Path("twoband_refinement_data.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n")
    print("Saved twoband_refinement_data.json")


if __name__ == "__main__":
    main()
