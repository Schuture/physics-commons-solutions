#!/usr/bin/env python3
"""Finite-band, finite-reservoir stability check for the review example.

Numerical eigenvalue maxima are checked independently using a real quartic,
its Hurwitz determinant and exact real-root isolation. See CERTIFICATE.md.
"""

from __future__ import annotations

import json
import math
from dataclasses import replace
from pathlib import Path

import numpy as np
import sympy as sp
from scipy.optimize import brentq, minimize_scalar

from spectrum_and_stability import exact_modes_yukawa2d, make_parameter_sets, finite_band_check


K_MAX = 2.9e6
TAU_MIN, TAU_MAX = 1.0e-15, 0.1


def example(eta=None):
    p = make_parameter_sets()["busley2022_box_stein"]
    return replace(
        p,
        name="80 um box, thermal scan",
        n0_2d=100.0e12,
        g_tilde_override=1.47e-5,
        g_tilde_K=0.0,
        eta_KS=p.eta_KS if eta is None else eta,
    )


def largest_growth(p, tau, ks, refine=False):
    """Maximum Im(omega) over all four branches, with both endpoints retained."""
    pt = replace(p, tau_th=tau)

    def growth(k):
        return float(exact_modes_yukawa2d(float(k), pt)[0].imag)

    vals = np.array([growth(k) for k in ks])
    j = np.argmax(vals)
    best = (float(vals[j]), float(ks[j]))
    if refine:
        for i in 1 + np.where((vals[1:-1] >= vals[:-2]) & (vals[1:-1] > vals[2:]))[0]:
            res = minimize_scalar(
                lambda k: -growth(k), method="bounded", bounds=(ks[i - 1], ks[i + 1]), options={"xatol": 1e-6}
            )
            best = max(best, (-float(res.fun), float(res.x)))
    return best


def direct_check(p):
    """Bracket in log time and refine in log time. Report the posted grid too."""
    k_old = np.geomspace(1.0e2, K_MAX, 64)
    k_old = k_old[k_old >= p.k_min_box]
    tol = 1.0e-6 * max(p.kappa, p.mu_T, p.mu_K, 1.0)
    out = {}
    for name, ks, refine, target in (
        ("posted_grid_sign", k_old, False, 0.0),
        ("posted_grid_tolerance", k_old, False, tol),
        ("inclusive_65", np.geomspace(p.k_min_box, K_MAX, 65), False, 0.0),
        ("inclusive_257", np.geomspace(p.k_min_box, K_MAX, 257), False, 0.0),
        ("refined", np.geomspace(p.k_min_box, K_MAX, 129), True, 0.0),
    ):

        def f(log_tau):
            return largest_growth(p, math.exp(log_tau), ks, refine)[0] - target

        edges = []
        for lo, hi in ((1.0e-14, 2.0e-14), (1.0e-7, 1.0e-6)):
            tau = math.exp(brentq(f, math.log(lo), math.log(hi), xtol=1.0e-11))
            growth, k = largest_growth(p, tau, ks, refine)
            edges.append({"tau_s": tau, "k_m_inv": k, "max_Im_s_inv": growth})
        out[name] = {"n_k": len(ks), "first_k_m_inv": float(ks[0]), "threshold_s_inv": target, "edges": edges}
    return out


def rational(v):
    """Take decimal representations of the normalized input coefficients as exact."""
    return sp.Rational(str(float(v)))


def hurwitz_data(p):
    assert p.g_tilde_K == p.mu_R == p.b_R == p.D_M == 0.0
    x, u = sp.symbols("x u")
    eta, d, r, c, m = map(
        rational,
        [p.eta_KS, 2 * p.D_th / p.hbar_over_m, p.gamma_R / p.kappa, p.Gamma_c / p.kappa, p.mu_T / p.kappa],
    )
    a = 1 + eta**2
    g = u + d * x
    a3 = a * (g + r) + 2 * eta * x
    a2 = a * r * g + 2 * eta * x * (r + g) + x**2 + 2 * m * u * eta + c
    a1 = 2 * eta * x * r * g + x**2 * (r + g) + 2 * m * u * (x + eta * r) + c * g
    a0 = x**2 * r * g + 2 * m * u * x * r
    H = sp.Poly(a3 * a2 * a1 - a * a1**2 - a3**2 * a0, x, u)
    H = H.clear_denoms(convert=True)[1].primitive()[1]
    xl, xh = (rational(0.5 * p.hbar_over_m * k * k / p.kappa) for k in (p.k_min_box, K_MAX))
    return H, xl, xh, dict(eta=eta, d=d, r=r, c=c, m=m, x_lo=xl, x_hi=xh)


def interval_positive(poly, lo, hi):
    """Simple exact lower bound for a univariate polynomial on 0 < lo <= u <= hi."""
    return bool(sum(a * (lo if a >= 0 else hi) ** i for (i,), a in poly.terms()) > 0)


def classify_slice(P, xl, xh):
    """P is H(x,u_fixed). Identify negative witnesses, or exclude all roots."""
    if P.eval(xl) < 0:
        return {"status": "growth", "witness_x": float(xl), "x_rational": str(xl)}
    roots = P.intervals(inf=xl, sup=xh, eps=sp.Rational("1e-12"))
    if len(roots) == 0 and P.eval(xl) > 0:
        return {"status": "damped", "n_roots_in_x": 0}
    for j, ((_, h), _mult) in enumerate(roots):
        y = (h + (roots[j + 1][0][0] if j + 1 < len(roots) else xh)) / 2
        if P.eval(y) < 0:
            return {"status": "growth", "witness_x": float(y), "x_rational": str(y)}
    raise ArithmeticError("Unexpected marginal sample.")


def certify(p):
    """All possible zero minima occur at an endpoint or a repeated root in x."""
    H, xl, xh, pars = hurwitz_data(p)
    x, u = H.gens
    if H.degree(x) != 6 or H.degree(u) != 3:
        raise ArithmeticError("Unexpected degree of Hurwitz polynomial")
    umin = 1 / (rational(p.kappa) * rational(TAU_MAX))
    umax = 1 / (rational(p.kappa) * rational(TAU_MIN))
    loci = {"k_min": H.eval(x, xl), "k_max": H.eval(x, xh), "multiple": H.resultant(H.diff(x))}
    candidates = []
    for kind, P in loci.items():
        for (lo, hi), mult in P.intervals(inf=0, eps=sp.Rational("1e-16"), fast=True):
            if hi < umin or lo > umax:
                continue
            while lo < hi and 10**13 * (hi - lo) >= hi + lo:
                mid = (lo + hi) / 2
                if P.eval(mid) == 0:
                    lo = hi = mid
                elif P.eval(lo) * P.eval(mid) < 0:
                    hi = mid
                else:
                    lo = mid
            assert umin < lo <= hi < umax
            candidates.append((lo, hi, kind))
    candidates.sort()
    bounds = [umin] + [val for low, high, _ in candidates for val in (low, high)] + [umax]
    slices = []
    for lo, hi in zip(bounds[::2], bounds[1::2]):
        assert lo < hi
        sample = (lo + hi) / 2
        slices.append(
            {
                "u_sample": float(sample),
                "u_rational": str(sample),
                **classify_slice(H.eval(u, sample), xl, xh),
            }
        )
    shifted = sp.Poly(H.as_expr().subs(x, x + xl), x)
    events, crossings = [], []
    for i, (lo, hi, kind) in enumerate(candidates):
        tau = float(2 / ((lo + hi) * rational(p.kappa)))
        event = {"source": kind, "tau_s": tau, "u_bracket": [str(lo), str(hi)]}
        left, right = slices[i]["status"], slices[i + 1]["status"]
        if left != right:
            # Existence by sign change and continuity. The bracket isolates one root.
            event["role"] = "transition"
            crossings.append(tau)
        elif left == "damped":
            # Coefficients of H(x_lo+y,u) are positive throughout this bracket.
            assert all(interval_positive(sp.Poly(z, u), lo, hi) for z in shifted.all_coeffs())
            event["role"] = "damped (positive shifted coefficients)"
        else:
            # Test a fixed momentum throughout the bracket (midpoint first for compatibility).
            midpoint = (xl + xh) / 2
            if interval_positive(-H.eval(x, midpoint), lo, hi):
                event["role"] = "growth (negative at midpoint in x)"
            else:
                trials = [xl, sp.Rational(slices[i]["x_rational"]), sp.Rational(slices[i + 1]["x_rational"])]
                witness = next((w for w in trials if xl <= w <= xh and interval_positive(-H.eval(x, w), lo, hi)), None)
                if witness is None:
                    raise ArithmeticError("Could not certify negative interior witness on growth bracket.")
                event["role"] = "growth (negative at rational witness)"
                event["x_witness_rational"] = str(witness)
        events.append(event)
    assert len(crossings) == 2
    assert slices[0]["status"] == slices[-1]["status"] == "damped"
    return {
        "decimal_parameters": {k: str(v) for k, v in pars.items()},
        "degrees": {k: P.degree() for k, P in loci.items()},
        "increasing_u_samples": slices,
        "increasing_u_events": events,
        "unstable_window_s": sorted(crossings),
    }


def run(p):
    from phase_diagram import classify_point

    cert = certify(p)
    direct = direct_check(p)
    assert np.allclose(
        cert["unstable_window_s"], [w["tau_s"] for w in direct["refined"]["edges"]], rtol=1e-7, atol=0
    )
    ks = np.geomspace(p.k_min_box, K_MAX, 257)
    rows = []
    for tau in (
        9.50e-15,
        1e-14,
        1.3e-14,
        1.31e-14,
        2e-14,
        1e-12,
        1e-9,
        1e-7,
        4.5e-7,
        4.6e-7,
        5e-7,
        1e-6,
        2e-6,
        1e-5,
        0.1,
    ):
        growth, k = largest_growth(p, tau, ks, refine=True)
        pt = replace(p, tau_th=tau)
        st, q = classify_point(pt, ks)
        rows.append(
            {
                "tau_s": tau,
                "max_Im_s_inv": growth,
                "k_at_max_m_inv": k,
                "sampled_Acoustic_Q": q if st == 2 else None,
                "max_Re_over_eps_on_grid": finite_band_check(pt, "yukawa2d")["max_Re_over_eps"],
            }
        )
    return {"eta_KS": p.eta_KS, "certificate": cert, "direct": direct, "samples": rows}


def edge_scans():
    """Resolve each zero of the growth rate. Keep plotted samples in SI units."""
    code, rounded = example(), example(2.55e-4)
    band = np.geomspace(code.k_min_box, K_MAX, 65)
    posted = np.geomspace(1.0e2, K_MAX, 64)
    posted = posted[posted >= code.k_min_box]
    result = {}
    for label, start, stop in [("onset", 12.92e-15, 13.11e-15), ("recovery", 0.34e-6, 0.56e-6)]:
        taus = np.linspace(start, stop, 61)
        result[label] = {
            "tau_s": taus.tolist(),
            "G_rounded_s_inv": [largest_growth(rounded, t, band, True)[0] for t in taus],
            "G_as_in_code_s_inv": [largest_growth(code, t, band, True)[0] for t in taus],
            "G_posted_grid_s_inv": [largest_growth(code, t, posted)[0] for t in taus],
        }
    return result


def plot_window(data):
    """Overview of the certified interval and numerical zooms at its two edges."""
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    deep, blue, red = "#193651", "#10679a", "#b34924"
    bounds = data["rounded_eta"]["certificate"]["unstable_window_s"]
    onset, recovery = bounds
    left, right = data["tau_interval_s"]
    fig = plt.figure(figsize=(10.8, 4.65), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=[0.9, 3])
    top = fig.add_subplot(grid[0, :])
    top.set_xscale("log")
    for a, b, shade, text in [
        (left, onset, "#d2eaf1", "Damped"),
        (onset, recovery, "#fae0cd", "Growing mode"),
        (recovery, right, "#d2eaf1", "Damped"),
    ]:
        top.axvspan(a, b, color=shade, lw=0)
        top.text(np.sqrt(a * b), 0.5, text, ha="center", va="center", color=deep, size=9, weight="bold")
    top.set_xlim(left, right)
    top.set_xticks(
        [1e-15, 1e-14, 1e-12, 1e-9, 1e-6, 1e-3, 0.1],
        ["1 fs", "10 fs", "1 ps", "1 ns", "1 µs", "1 ms", "0.1 s"],
    )
    top.set_yticks([])
    top.set_title(
        r"Stationary 80 µm box at fixed interaction   ·   $\eta_{\rm KS}=2.55\times10^{-4}$",
        loc="left",
        fontsize=12,
        color=deep,
        weight="bold",
        pad=10,
    )
    for spine in top.spines.values():
        spine.set_visible(False)
    top.tick_params(axis="x", labelsize=9, color=deep)
    for i, (name, unit, scale) in enumerate([("onset", "fs", 1e15), ("recovery", "µs", 1e6)]):
        ax = fig.add_subplot(grid[1, i])
        scan = data["edge_scans"][name]
        time = np.array(scan["tau_s"]) * scale
        ax.axhline(0.0, color="#485b68", lw=1.0, zorder=0)
        series = "G_rounded_s_inv" if i == 0 else "G_as_in_code_s_inv"
        main_label = (
            r"Full band, $\eta=2.55\times10^{-4}$" if i == 0 else r"Full band, $\eta=2.54608\times10^{-4}$"
        )
        ax.plot(time, np.array(scan[series]) * 1e-6, color=blue, lw=2.2, label=main_label)
        if i == 0:
            label = r"Full band, $\eta=2.54608\times10^{-4}$"
            y = np.array(scan["G_as_in_code_s_inv"])
            t2 = data["as_in_code"]["certificate"]["unstable_window_s"][0]
            title = "(a) Onset of growth"
            t1 = onset
        else:
            label = r"Posted grid, $\eta=2.54608\times10^{-4}$"
            y = np.array(scan["G_posted_grid_s_inv"])
            t2 = data["as_in_code"]["direct"]["posted_grid_sign"]["edges"][1]["tau_s"]
            title = "(b) Recovery of damping"
            t1 = data["as_in_code"]["certificate"]["unstable_window_s"][1]
        ax.plot(time, y * 1e-6, color=red, lw=1.8, ls="--", label=label)
        offsets = ((10, -20), (-10, 12)) if i == 0 else ((10, 12), (-10, -20))
        for t, color, offset in [(t1, blue, offsets[0]), (t2, red, offsets[1])]:
            ax.scatter(t * scale, 0.0, s=34, c=color, edgecolors="white", zorder=5)
            ax.annotate(
                f"{t * scale:.4f}",
                (t * scale, 0.0),
                textcoords="offset points",
                xytext=offset,
                ha="left" if offset[0] > 0 else "right",
                color=color,
                fontsize=9,
                weight="bold",
            )
        ax.set_title(title, loc="left", color=deep, fontsize=11, weight="bold", pad=7)
        ax.set_xlim(time[0], time[-1])
        ax.set_xlabel(f"Thermal time ({unit})")
        ax.set_ylabel(r"Peak growth $G$  ($10^6\ \mathrm{s}^{-1}$)")
        ax.grid(alpha=0.18)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=9)
        ax.legend(
            fontsize=8.8, loc="upper left" if i == 0 else "upper right", frameon=False, handlelength=2.5
        )
    fig.savefig(Path(__file__).with_name("fig_stability_window.png"), dpi=160)
    plt.close(fig)


def main():
    if not __debug__:
        raise RuntimeError("Run with standard Python settings to enable certificate checks.")
    p = example()
    data = {
        "model": "yukawa2d, stationary, no Kerr, mu_R=b_R=D_M=0",
        "n0_um_minus2": p.n0_2d * 1e-12,
        "g_tilde_T": p.g_tilde_T,
        "L_box_um": p.L_box * 1e6,
        "k_band_m_inv": [p.k_min_box, K_MAX],
        "tau_interval_s": [TAU_MIN, TAU_MAX],
        "kappa_s_inv": p.kappa,
        "Gamma_c_s_inv": p.Gamma_c,
        "gamma_R_s_inv": p.gamma_R,
        "D_th_m2_s": p.D_th,
        "hbar_over_m_m2_s": p.hbar_over_m,
        "mu_T_s_inv": p.mu_T,
        "Gamma_eff_s_inv": p.Gamma_eff,
        "adiabatic_bulk_eta0_D0_tau_s": ((p.mu_T / p.Gamma_eff) ** 2 - 1) / p.Gamma_eff,
        "as_in_code": run(p),
        "rounded_eta": run(example(2.55e-4)),
    }
    data["edge_scans"] = edge_scans()
    for key in ("as_in_code", "rounded_eta"):
        print(key, data[key]["certificate"]["unstable_window_s"])
        for tag, row in data[key]["direct"].items():
            print(tag, [e["tau_s"] for e in row["edges"]])
        for row in data[key]["samples"]:
            print(row)
    Path(__file__).with_name("stability_window.json").write_text(
        json.dumps(data, indent=2, allow_nan=False) + "\n"
    )
    plot_window(data)


if __name__ == "__main__":
    main()
