"""Finite-pulse diagnostic for Corollary 1 using a truncated oscillator basis.

This is the continuum periodic-potential model, not a finite-q lattice.
For positive B the guiding-center coordinate separates. Propagate just
the initially second eigenstate to get the filling +2 minus +1 current.
Only the analytic bound in solution.md is used in the no-go argument.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import eval_genlaguerre, gammaln, roots_hermite

import hhg_solver as hs
from verify_pulse_windows import ORDERS, REVIEW, exact_samples, sampled


G = np.sqrt(2*np.pi)
NT = 600


def plane_wave(levels, k):
    """Projection of exp(i k X) onto oscillator levels 0,...,levels-1."""
    n = np.arange(levels)
    lo = np.minimum(n[:, None], n)
    d = np.abs(n[:, None] - n)
    logfactor = 0.5*(gammaln(lo+1) - gammaln(lo+d+1)) - k*k/4
    return np.exp(logfactor) * (1j*k/np.sqrt(2))**d * eval_genlaguerre(lo, d, k*k/2)


def quadrature_check(levels):
    """Independently integrate both plane waves using the Hermite recurrence."""
    x, w = roots_hermite(2*levels + 80)
    h = np.empty((levels, len(x)))
    h[0] = np.pi**(-0.25)
    h[1] = np.sqrt(2)*x*h[0]
    for j in range(2, levels):
        h[j] = np.sqrt(2/j)*x*h[j-1] - np.sqrt((j-1)/j)*h[j-2]
    return float(max(np.max(np.abs((h * (w*np.exp(1j*k*x))) @ h.T - plane_wave(levels, k)))
                     for k in (G, 2*G)))


def run_case(lam, levels=40, centers=12, tol=2e-10):
    """Average over guiding centers, with V(X+x0)=cos(G(X+x0))+sin(2G(X+x0))/2."""
    A, _, T = hs.make_smooth_pulse(**REVIEW)
    theta = -2*np.pi*np.arange(centers)[:, None, None]/centers
    v = (np.exp(1j*theta)*plane_wave(levels, G)).real
    v += 0.5*(np.exp(2j*theta)*plane_wave(levels, 2*G)).imag
    # Drop 3/2 + |A|^2/2 times identity, retaining all field terms in velocity.
    h0 = (np.diag(np.arange(levels, dtype=float) - 1) + lam*v).astype(complex)
    e, u = np.linalg.eigh(h0)
    psi0 = u[..., 1].copy()
    ladder = np.sqrt(np.arange(1, levels)/2)

    def rhs(t, flat):
        psi = flat.reshape(centers, levels)
        ax, ay = A(t)
        hp = (h0 @ psi[..., None])[..., 0]
        hp[:, :-1] += (ay - 1j*ax)*ladder*psi[:, 1:]
        hp[:, 1:] += (ay + 1j*ax)*ladder*psi[:, :-1]
        return (-1j*hp).ravel()

    ts = np.linspace(0, T, NT, endpoint=False)
    sol = solve_ivp(rhs, (0., T), psi0.ravel(), method="DOP853",
                    t_eval=ts, rtol=tol, atol=tol*0.01)
    if not sol.success:
        raise RuntimeError(sol.message)
    states = sol.y.T.reshape(NT, centers, levels)
    norm_error = float(np.max(np.abs(np.sum(np.abs(states)**2, axis=-1)-1)))
    assert norm_error < 1e-7
    a = 2*np.mean(np.sum(states[..., :-1].conj()*states[..., 1:] * ladder, axis=-1), axis=1)
    # 2*ladder gives sqrt(2) times the lowering-operator matrix.
    # Its expectation has real and imaginary parts <X> and <P>.
    velocity = np.column_stack((a.imag, a.real)) + np.array([A(t) for t in ts])
    current = -velocity/(2*np.pi)
    jl = exact_samples(REVIEW, 2, NT) - exact_samples(REVIEW, 1, NT)
    delta = sampled(REVIEW, current)
    landau = sampled(REVIEW, jl)
    data = {"lambda": lam, "levels": levels, "centers": centers, "rtol": tol,
            "max_norm2_error": norm_error,
            "sampled_gaps": [float(e[:, j+1].min() - e[:, j].max()) for j in (0, 1)],
            "max_time_error_vs_Landau": float(np.max(np.linalg.norm(current-jl, axis=1))),
            "bins": {str(n): {"raw_xy_re_im": [[float(x.real),float(x.imag)] for x in z],
                              "linear_xy_re_im": [[float(x.real),float(x.imag)] for x in l],
                              "raw_norm": float(np.linalg.norm(z)),
                              "linear_norm": float(np.linalg.norm(l)),
                              "residual_norm": float(np.linalg.norm(z-l))}
                     for n,z,l in zip(ORDERS, delta, landau)}}
    b = data["bins"]["2"]
    print("lambda=%.4g levels=%d centers=%d tol=%g  raw2=%.10g  err2=%.5g  errT=%.4g  norm=%.3g" % (
        lam, levels, centers, tol, b["raw_norm"], b["residual_norm"],
        data["max_time_error_vs_Landau"], norm_error), flush=True)
    return data, delta


def main():
    qerr = quadrature_check(56)
    print("plane-wave matrix check:", qerr, flush=True)
    assert qerr < 1e-11
    rows, baseline = [], {}
    for lam in (0., 0.01, 0.02, 0.05, 0.1):
        row, baseline[lam] = run_case(lam)
        rows.append(row)
    assert rows[0]["max_time_error_vs_Landau"] < 1e-8
    data = {"drive": REVIEW, "Nt": NT, "nu": [1, 2], "window": "symmetric Hann / sum(weights)",
            "G": float(G), "plane_wave_quadrature_error_levels56": qerr, "rows": rows}
    combined = {"levels": 56, "centers": 24, "tol": 2e-12}
    for lam, changes in [(0.01, [combined]),
                         (0.1, [{"levels": 56}, {"centers": 24}, {"tol": 2e-12}, combined])]:
        refinements = []
        for options in changes:
            row, fine = run_case(lam, **options)
            diff = {str(n): float(np.linalg.norm(d)) for n, d in zip(ORDERS, fine-baseline[lam])}
            print("  max difference", max(diff.values()), flush=True)
            refinements.append({"fine": row, "bin_changes": diff})
        data[f"refinements_lambda_{lam}"] = refinements
    path = Path(__file__).with_name("periodic_windows.json")
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    print("Wrote", path.name)


if __name__ == "__main__":
    main()
