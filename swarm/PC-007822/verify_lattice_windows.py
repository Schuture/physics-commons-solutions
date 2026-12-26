"""Raw +2 minus +1 Harper-Hofstadter spectra, compared to the Landau difference.

No linear signal is removed from the simulated observations. We report both
the raw difference and the error incurred by replacing it by the predicted
*nonzero* signal for the review pulse. A second pulse tests the zero case.

The q-site Hamiltonian, signs, and Peierls coupling are those of hhg_solver.
Only the extra occupied state at filling 2 has to be propagated. For speed
use a split operator, checking it against the original dense propagator.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.sparse import csc_matrix, diags
from scipy.sparse.linalg import eigsh

import hhg_solver as hs
from verify_pulse_windows import COMMENSURATE, REVIEW, continuous, exact_samples, sampled


def initial_state(q, X, Y):
    """Return the second eigenstate and both adjacent gaps at a single k.

    X and Y are dimensionless phases kx*a, ky*a. The starting vector for
    the sparse solver is fixed so the same initial-value problem is used.
    """
    _, t, phi = hs.hofstadter_params(q)
    m = np.arange(q)
    shift = csc_matrix((np.full(q, np.exp(1j * X)), ((m+1) % q, m)), shape=(q, q))
    H = diags(4*t - 2*t*np.cos(Y - phi*m)) - t*(shift + shift.getH())
    v0 = np.random.default_rng(0).normal(size=q)
    e, v = eigsh(H.tocsc(), k=3, sigma=-0.1, which="LM", v0=v0, tol=1e-13)
    perm = np.argsort(e)
    e, v = e[perm], v[:, perm]
    residual = np.linalg.norm(H @ v - v * e, axis=0).max()
    assert residual < 1e-9 and np.all(np.diff(e) > 0)
    return v[:, 1], np.diff(e), float(residual)


def initial_grid(q, nk):
    """Use one magnetic period in each phase, including the reduced ky period.

    Shifting ky*a by 2*pi/q conjugates H and the two velocities by the same
    cyclic shift even during the drive, so the other ky periods are identical.
    """
    angles = np.arange(nk) * (2*np.pi / (q*nk))
    X, Y = np.meshgrid(angles, angles, indexing="ij")
    X, Y = X.ravel(), Y.ravel()
    states, gaps, errors = zip(*(initial_state(q, x, y) for x, y in zip(X, Y)))
    return np.stack(states), X, Y, np.min(gaps, axis=0), max(errors)


def solve(pulse, q, nk, nt, substeps=1):
    """Fourth-order symmetric composition of midpoint Strang steps.

    The x hopping is diagonal in site momentum, y hopping in site index.
    Each exponential is unitary. Refine substeps without shifting observation
    times or changing the definition of the Hann window.
    """
    a, t, phi = hs.hofstadter_params(q)
    A, _, T = hs.make_smooth_pulse(**pulse)
    psi, X, Y, gaps, residual = initial_grid(q, nk)
    p = 2*np.pi*np.arange(q)/q
    x0 = X[:, None] - p
    y0 = Y[:, None] - phi*np.arange(q)
    j = np.empty((nt, 2))
    dt = T/nt
    h = dt/substeps
    # Palindromic step lengths sum to one, with vanishing sum of cubes.
    c = 1 / (2 - 2**(1/3))
    steps = (c*h, (1-2*c)*h, c*h)
    norm_err = 0.0
    scale = -2*t*a/(2*np.pi*nk**2)
    for k in range(nt):
        ax, ay = A(k*dt)
        pk = np.abs(np.fft.fft(psi, axis=-1))**2/q
        pm = np.abs(psi)**2
        j[k, 0] = scale * np.sum(pk * np.sin(x0 + a*ax))
        j[k, 1] = scale * np.sum(pm * np.sin(y0 + a*ay))
        norm_err = max(norm_err, float(np.max(np.abs(pm.sum(axis=-1) - 1))))
        if k == nt-1:
            break
        for i in range(substeps):
            tm = k*dt + i*h
            for ds in steps:
                ax, ay = A(tm + 0.5*ds)
                # Drop the scalar 4*t*I, which only changes the global phase.
                ey = np.exp((1j*t*ds)*np.cos(y0 + a*ay))
                ex = np.exp((2j*t*ds)*np.cos(x0 + a*ax))
                psi = ey * np.fft.ifft(ex * np.fft.fft(ey * psi, axis=-1), axis=-1)
                tm += ds
    assert norm_err < 1e-9
    return j, {"q": q, "Nk_reduced": nk, "Nt": nt, "substeps": substeps,
               "min_sampled_adjacent_gaps": [float(x) for x in gaps],
               "max_initial_eigen_residual": residual, "max_norm2_drift": norm_err}


def dense_test():
    """Check against two separate filled-band runs of the original solver.

    At q=16 the full-zone 3 by 3 grid maps to the same reduced grid (the
    integers 16 and 3 are coprime). Compare at fixed output times.
    """
    q, nk, nt = 16, 3, 600
    js, _ = solve(REVIEW, q, nk, nt, substeps=2)
    A, _, T = hs.make_smooth_pulse(**REVIEW)
    rows = []
    for factor in (1, 2, 4):
        ts = np.linspace(0, T, nt*factor, endpoint=False)
        j1, j2 = (np.column_stack(hs.propagate_hofstadter_current(q, nu, A, ts, nk)[:2])
                  for nu in (1, 2))
        diff = (j2 - j1)[::factor] - js
        rows.append({"dense_Nt": len(ts),
                     "max_time_discrepancy": float(np.linalg.norm(diff, axis=1).max()),
                     "n2_discrepancy": float(np.linalg.norm(sampled(REVIEW, diff, (2,))))})
    assert rows[-1]["max_time_discrepancy"] < rows[0]["max_time_discrepancy"]/10
    return {"q": q, "Nk": nk, "split_Nt": nt, "split_substeps": 2, "comparison": rows}


def xy_re_im(z):
    return [[float(u.real), float(u.imag)] for u in z]


def pair_row(pulse, q, nk=2, nt=600, substeps=2, periodic=False, orders=(2, 3)):
    """Raw vector distance and vector residual using the *same* projection."""
    j, row = solve(pulse, q, nk, nt, substeps)
    jl = exact_samples(pulse, 2, nt) - exact_samples(pulse, 1, nt)
    raw = sampled(pulse, j, orders, periodic=periodic)
    lin = sampled(pulse, jl, orders, periodic=periodic)
    row["max_time_residual"] = float(np.linalg.norm(j - jl, axis=1).max())
    row["bins"] = {
        str(n): {"raw_xy_re_im": xy_re_im(r), "linear_xy_re_im": xy_re_im(l),
                 "raw_norm": float(np.linalg.norm(r)), "linear_norm": float(np.linalg.norm(l)),
                 "residual_norm": float(np.linalg.norm(r-l)),
                 "q_times_residual": float(q*np.linalg.norm(r-l))}
        for n, r, l in zip(orders, raw, lin)
    }
    return row, raw


def scan(pulse, qs, nt, substeps, periodic):
    rows = []
    refinements = []
    orders = (2, 3, 4, 5, 7)
    for q in qs:
        row, raw = pair_row(pulse, q, nt=nt, substeps=substeps, periodic=periodic, orders=orders)
        rows.append(row)
        print("q=%4d raw2=%.9g  LL2=%.9g  err2=%.5g  q*err2=%.5g  err3=%.5g" % (
            q, row["bins"]["2"]["raw_norm"], row["bins"]["2"]["linear_norm"],
            row["bins"]["2"]["residual_norm"], row["bins"]["2"]["q_times_residual"],
            row["bins"]["3"]["residual_norm"]), flush=True)
        if q in (qs[0], qs[-1]):
            for nk, sub in ((3, substeps), (2, 2*substeps)):
                fine, z = pair_row(pulse, q, nk=nk, nt=nt, substeps=sub,
                                   periodic=periodic, orders=orders)
                changes = {str(n): float(np.linalg.norm(d)) for n, d in zip(orders, z-raw)}
                refinements.append({"fine": fine, "bin_changes": changes})
                print("  Nk=%d  substeps=%d  max change=%.5g" % (nk, sub, max(changes.values())),
                      flush=True)
    return {"drive": pulse, "fillings": [1, 2], "order_list": orders,
            "window": ("periodic" if periodic else "symmetric") + " Hann divided by weight sum",
            "continuous_Landau_n2": float(np.linalg.norm(continuous(pulse, 1, (2,)))),
            "rows": rows, "refinements": refinements}


def main():
    dense = dense_test()
    print(dense, flush=True)
    review = scan(REVIEW, (32, 64, 128, 256, 512, 1024), nt=600, substeps=2, periodic=False)
    zero = scan(COMMENSURATE, (64, 128, 256, 512), nt=1200, substeps=3, periodic=True)
    data = {"dense_cross_check": dense, "four_cycle": review, "ten_cycle": zero}
    dest = Path(__file__).with_name("lattice_windows.json")
    dest.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print("Wrote", dest.name)


if __name__ == "__main__":
    main()
