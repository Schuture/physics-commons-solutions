#!/usr/bin/env python3
"""Reproduce the strict large-N pole checks and controls in section 5.3.

Run "python3 review_checks.py" from this directory to solve and save.
Run "python3 review_checks.py --review-only" to solve just the two requested
cases and check their residuals without overwriting the archived coefficients.
Run "python3 review_checks.py --verify" for the independent coefficient replay
(NumPy and mpmath only). It checks sampled residuals, not optimality.
"""
import argparse
from importlib.metadata import version
import json
from pathlib import Path
import platform

import mpmath as mp
import numpy as np


OUTPUT = Path(__file__).with_name("review_results.json")
# Entries specify the role, lambda, N1, N2, m_max, M_s and K_theta.
# Only the basis changes between a control and its corresponding review case.
CASES = (
    ("review", 0.20, 10, 5, 12, 120, 64),
    ("review", 0.25, 12, 6, 12, 100, 56),
    ("control", 0.20, 8, 4, 12, 120, 64),
    ("control", 0.25, 10, 5, 12, 100, 56),
    ("comparison", 0.35, 10, 5, 12, 120, 64),
    ("comparison", 0.35, 12, 6, 12, 100, 56),
    ("comparison", 0.75, 12, 6, 12, 100, 56),
    ("waves", 0.20, 10, 5, 20, 120, 64),
    ("waves", 0.25, 12, 6, 20, 100, 56),
)


def parameters(case):
    _, lam, n1, n2, mm, ms, kth = case
    return dict(lam=lam, sB=2.0, N1=n1, N2=n2, m_max=mm, M_s=ms, K_th=kth,
                has_pole=True, objective="max_gB2", add_odd=False, tol=1e-9)


def solve(cases=CASES):
    from bootstrap_cs import exact_gB2, solve_multich_strict

    rows = []
    for case in cases:
        args = parameters(case)
        print("Solving", case, flush=True)
        r = solve_multich_strict(**args, return_solution=True)
        exact = exact_gB2(args["sB"], args["lam"])
        r.update(role=case[0], **args, exact_1404=exact, ratio=r["val"] / exact)
        rows.append(r)
        print(f"  {r['val']:.6f} / {exact:.6f} = {r['ratio']:.6f}, "
              f"vI={r['os_viol_I']:+.5e} [{r['status']}]", flush=True)
    data = {
        "python": platform.python_version(),
        "packages": {p: version(p) for p in ("numpy", "scipy", "cvxpy", "clarabel", "mpmath")},
        "solver": "CLARABEL",
        "rows": rows,
    }
    return data


def explicit_residue(sB, lam):
    """Evaluate the residue in section 2.3 without the solver's mp.diff.

    For a = atanh(sqrt(s)/2), a' = 1/(sqrt(s)*(4-s)). Differentiating
    h_lambda and cancelling sech(lambda*a)^2 gives the denominator below.
    """
    with mp.workdps(50):
        s, l = mp.mpf(str(sB)), mp.mpf(str(lam))
        root = mp.sqrt(s)
        a = mp.atanh(root / 2)
        if not l:
            return float(4 * mp.pi * root / (1 / (root * (4 - s)) - a / (2 * s)))
        den = l / (root * (4 - s)) - mp.sinh(2 * l * a) / (4 * s)
        return float(4 * root * mp.sin(mp.pi * l) / den)


def direct(row, a, b, c):
    """Evaluate the parity-even direct amplitude from named coefficients."""
    coeff = row["coefficients"]
    q = [np.sqrt((4 - v).astype(complex)).conj() for v in (a, b, c)]
    r0 = np.sqrt(8 / 3)
    rho = [(r0 - v) / (r0 + v) for v in q]
    d = coeff["c0"] + coeff["pole2"] / (row["sB"] - b)
    for i, v in enumerate(q):
        # Addition without += allows the first angular broadcast.
        d = d + coeff[f"sq{i+1}"] * v
    for i, r in enumerate(rho):
        for n in range(1, row["N1"] + 1):
            d += coeff[f"r{i+1}^{n}"] * r**n
        for j in range(i + 1, 3):
            for p in range(1, row["N2"]):
                for k in range(1, row["N2"] - p + 1):
                    d += coeff[f"r{i+1}^{p}r{j+1}^{k}"] * r**p * rho[j]**k
    return d


def energies(row):
    phi = np.linspace(1e-4, np.pi - 1e-4, row["M_s"])
    fit = np.unique(np.r_[4 + (8/3)*np.tan(phi/2)**2, 4 + np.geomspace(1e-6, 1e8, 30)])
    test = np.unique(np.r_[4 + np.geomspace(1e-7, 1e-1, 40),
                           np.linspace(4.1, 60., 60), np.geomspace(60., 1e10, 50)])
    return fit, test


def residuals(row, s_grid, k, m_limit):
    """Independent FFT projection on one grid, with |m| <= m_limit."""
    s = s_grid[:, None]
    half = np.pi * np.arange(k)[None, :] / k
    t = -(s - 4) * np.sin(half)**2
    u = -(s - 4) * np.cos(half)**2
    m = np.arange(-m_limit, m_limit + 1)

    def project(a, b, c):
        return np.fft.fft(direct(row, a, b, c), axis=1)[:, m] / (4 * k * np.sqrt(s))

    lam = row["lam"]
    base = np.cos(np.pi * lam) + 1j * np.sign(m) * np.sin(np.pi * lam)
    singlet = np.abs(base + 1j * np.sinc(lam) * project(u, s, t)) - 1
    worst = np.unravel_index(singlet.argmax(), singlet.shape)
    adj = project(u, t, s).imag
    # t <-> u shifts the angle by pi. For even K, the symmetric/antisymmetric
    # half-sums reduce to the direct projection on their allowed waves.
    ff = project(s, t, u).imag
    return {
        "os_viol_I": float(singlet[worst]),
        "os_worst_m": int(m[worst[1]]),
        "os_worst_s": float(s_grid[worst[0]]),
        "os_min_ImA": float(adj.min()),
        "os_min_Ims": float(ff[:, m % 2 == 0].min()),
        "os_min_Ima": float(ff[:, m % 2 == 1].min()),
        "within_cutoff": float(singlet[:, abs(m) <= row["m_max"]].max()),
    }


def check_close(observed, expected, label, atol=2e-10):
    if not np.isclose(observed, expected, atol=atol, rtol=1e-12):
        raise ValueError(f"{label}: got {observed}, expected {expected}")


def verify(data, verbose=True, cases=CASES):
    """Replay the saved primal coefficients without importing CVXPY."""
    if len(data["rows"]) != len(cases):
        raise ValueError("Unexpected number of review cases")
    diagnostics = []
    for row, case in zip(data["rows"], cases):
        if row["role"] != case[0] or any(row[k] != v for k, v in parameters(case).items()):
            raise ValueError(f"Unexpected parameters for {case}")
        lam, mm = row["lam"], row["m_max"]
        n1, n2, coeff = row["N1"], row["N2"], row["coefficients"]
        if len(coeff) != 5 + 3*n1 + 3*n2*(n2-1)//2 or not np.isfinite(list(coeff.values())).all():
            raise ValueError(f"Bad coefficient vector for {case}")
        value = coeff["pole2"] * np.sinc(lam)
        pure_s = {"pole2", "sq2", "c0"} | {f"r2^{n}" for n in range(1, n1+1)}
        non2 = max(abs(v) for name, v in coeff.items() if name not in pure_s)
        check_close(non2, row["max_non_arg2_coeff"], "largest crossed coefficient")
        exact = explicit_residue(row["sB"], lam)
        check_close(value, row["val"], "pole objective")
        check_close(exact, row["exact_1404"], "reference")
        check_close(value / exact, row["ratio"], "ratio")
        fit, test = energies(row)
        # Hold the fit energies and wave cutoff fixed while changing the angular
        # quadrature. The next two comparisons change energies, then waves.
        inside = residuals(row, fit, row["K_th"], mm)
        fit80 = residuals(row, fit, 80, mm)
        outside = residuals(row, test, 80, mm + 8)
        for key in ("os_viol_I", "os_min_ImA", "os_min_Ims", "os_min_Ima"):
            check_close(outside[key], row[key], key)
        # Re-evaluate the exact reported pair, avoiding an argmax tie on controls.
        s = np.array([row["os_worst_s"]])
        m = row["os_worst_m"]
        if not np.any(np.isclose(s[0], test, rtol=5e-14, atol=0)) or abs(m) > mm + 8:
            raise ValueError("Worst pair lies outside the declared test grid")
        pair = []
        for k in (80, 320, 1280):
            half = np.pi * np.arange(k)[None, :] / k
            t, u = -(s - 4) * np.sin(half)**2, -(s - 4) * np.cos(half)**2
            # For even amplitudes a cosine projection suffices for either sign of m.
            f = (direct(row, u, s, t) * np.cos(2 * m * half)).mean() / (4 * np.sqrt(s[0]))
            identity = np.cos(np.pi * lam) + 1j * np.sign(m) * np.sin(np.pi * lam)
            pair.append(float(abs(identity + 1j * np.sinc(lam) * f) - 1))
        check_close(pair[0], row["os_viol_I"], "reported worst wave")
        diagnostics.append(dict(fit=inside, fit80=fit80, test=outside, fixed_pair=pair))
        if not verbose:
            continue
        print(f"{case[0]} lam={lam:.2f} basis=({row['N1']},{row['N2']}): "
              f"{value:.6f} / {exact:.6f} = {value/exact:.6f} [{row['status']}]")
        print(f"  Singlet max excess: fit {inside['os_viol_I']:+.5e}, "
              f"fit K=80 {fit80['os_viol_I']:+.5e}, "
              f"test |m|<={mm} {outside['within_cutoff']:+.5e}, "
              f"test |m|<={mm+8} {outside['os_viol_I']:+.5e}")
        print(f"  Test min Im (Adj,s,a): {outside['os_min_ImA']:+.5e}, "
              f"{outside['os_min_Ims']:+.5e}, {outside['os_min_Ima']:+.5e}")
        print(f"  Fixed (m,s)=({m},{s[0]:.6f}) excess K=80,320,1280: "
              + ", ".join(f"{x:+.8e}" for x in pair))
    if verbose:
        print("Objectives, ratios, and out-of-sample residuals reproduced from coefficients.")
    return diagnostics


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--verify", action="store_true",
                      help="check saved coefficients without running the optimizer")
    mode.add_argument("--review-only", action="store_true",
                      help="solve just the two review cases without writing files")
    opts = parser.parse_args()
    selected = [c for c in CASES if c[0] == "review"] if opts.review_only else CASES
    data = json.loads(OUTPUT.read_text()) if opts.verify else solve(selected)
    verify(data, cases=selected)
    if not (opts.verify or opts.review_only):
        OUTPUT.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
