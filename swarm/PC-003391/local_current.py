#!/usr/bin/env python3
"""Local occupation-dependent coefficients in solution.md, Eqs. (12)-(13).

This test keeps the dispersions and absorptive functions fixed when
subtracting the sign(E) weight. It does not compute a diffusion source.
All integration variables are measured in units of T.
"""

from __future__ import annotations

import argparse
from functools import lru_cache
import json
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import leggauss

from htl_transport_bvp import sm_top_thermal_masses

T = 100.0
SM = sm_top_thermal_masses(T)
M = 70.0 / T
G_L, G_R = 11.0 / T, 12.0 / T  # constant additions to Im X_I / 2
U, V = SM["mL2_over_T2"], SM["mR2_over_T2"]
BATH_INPUTS = (U, V, G_L, G_R)
E_EDGES = (
    0.0,
    0.2,
    0.5,
    0.8,
    1.0,
    1.2,
    1.5,
    2.0,
    3.0,
    4.0,
    5.0,
    6.0,
    8.0,
    10.0,
    14.0,
    18.0,
    24.0,
    32.0,
    40.0,
)
K_EDGES = (0.0, 0.1, 0.25, 0.5, 0.8, 1.2, 2.0, 3.0, 4.0, 6.0, 8.0, 16.0, 32.0, 64.0, 128.0)
PROBES = (0.1, 0.3, 0.6, 0.7, 1.0, 1.5, 2.4, 3.0, 5.0, 7.0, 10.0)


@lru_cache(None)
def rule(order):
    return leggauss(order)


def quadrature(edges, order):
    """Gauss-Legendre rule on each interval. Orientation follows the edges."""
    g, w = rule(order)
    a = np.asarray(edges[:-1])[:, None]
    b = np.asarray(edges[1:])[:, None]
    return ((b - a) * g / 2 + (a + b) / 2).ravel(), ((b - a) * w / 2).ravel()


def vector(z, k, mass2):
    """Retarded (A0, As, d_E A0, d_E As, d_k A0, d_k As), before adding the width."""
    if np.ndim(z) == 0:
        return tuple(v[0] for v in vector([z], k, mass2))
    z = np.array(z, complex)
    if mass2 == 0:
        return z, np.full_like(z, k), np.ones_like(z), 0 * z, 0 * z, np.ones_like(z)
    x = z / k
    # The two logs use the upper lip on the positive real cut.
    Q0 = (np.log(z + k) - np.log(z - k)) / 2
    a0 = z - mass2 * Q0 / k
    aS = k + mass2 * (1 - x * Q0) / k
    d0_E = 1 + mass2 / (z * z - k * k)
    d0_k = (mass2 / (k * k)) * (Q0 + x / (1 - x * x))
    dS_k = 1 - (mass2 / (k * k)) * (1 - 2 * x * Q0 - x * x / (1 - x * x))
    small = k < 0.05 * np.abs(z)
    if np.any(small):
        y = z[small]
        r = (k / y) ** 2
        a0[small] = y - (mass2 / y) * sum(r**j / (2 * j + 1) for j in range(7))
        aS[small] = k * (1 - mass2 / y**2 * sum(r**j / (2 * j + 3) for j in range(7)))
        d0_k[small] = -mass2 * k / y**3 * sum((2 * j + 2) * r**j / (2 * j + 3) for j in range(7))
        dS_k[small] = 1 - mass2 / y**2 * sum((2 * j + 1) * r**j / (2 * j + 3) for j in range(7))
    return a0, aS, d0_E, -d0_k, d0_k, dS_k


def factors(z, k, params):
    u, v, gl, gr = params
    L0, Ls = vector(z, k, u)[:2]
    R0, Rs, R0_E, Rs_E, R0_k, Rs_k = vector(z, k, v)
    L0 += 2j * gl
    R0 += 2j * gr
    dp = (L0 + Ls) * (R0 - Rs) - M * M
    dm = (L0 - Ls) * (R0 + Rs) - M * M
    return dp, dm, R0, Rs, R0_E, Rs_E, R0_k, Rs_k


def shifted_path(eta, emax, n):
    """0 -> i eta -> emax+i eta -> emax. No Fermi pole below i pi."""
    if not 0 < eta < np.pi:
        raise ValueError("Use an imaginary shift strictly between 0 and pi.")
    z, W = quadrature([x for x in E_EDGES if x < emax] + [emax], n)
    y, wy = quadrature([0, eta], n)
    return (
        np.concatenate([1j * y, z + 1j * eta, emax + 1j * y[::-1]]),
        np.concatenate([1j * wy, W, -1j * wy[::-1]]),
    )


def semicircle_path(k, n):
    """Second contour for the finite-width probes, across the real cut then above k."""
    radius = min(k / 3, 0.15)
    edges = sorted(
        set(
            E_EDGES
            + (48.0,)
            + tuple(k + d for d in (-1.0, -0.5, -0.25, 0.25, 0.5, 1.0, 1.5, 2.0) if k + d > 0)
        )
    )
    x, u = quadrature([e for e in edges if e < k - radius] + [k - radius], n)
    y, v = quadrature([k + radius] + [e for e in edges if e > k + radius], n)
    phi, w = quadrature([np.pi, 0.0], n)
    a = radius * np.exp(1j * phi)
    return np.concatenate([x, k + a, y]), np.concatenate([u, 1j * a * w, v])


def occupation_terms(k, path, params):
    """H terms, including both helicities and the derivative of the projectors."""
    z, w = path
    dp, dm, _, Rs, R0_E, Rs_E, R0_k, Rs_k = factors(z, k, params)
    N = (R0_E - Rs_E) / dp**2 + (R0_E + Rs_E) / dm**2
    J = ((R0_k - Rs_k) / dp**2 - (R0_k + Rs_k) / dm**2 - 4 * Rs / (k * dp * dm)) / 3
    weighted = -2 * w / (np.exp(z) + 1)
    return np.array([np.imag(weighted @ N), np.imag(weighted @ J)])


def absorptive(E, k, params):
    """Sum_h 2 Gamma_R,h / |D_h|^2 at real E, including the HTL discontinuity."""
    dp, dm, R0, Rs = factors(E, k, params)[:4]
    return np.imag(R0 - Rs) / np.abs(dp) ** 2 + np.imag(R0 + Rs) / np.abs(dm) ** 2


def statistical(k, emax, n, params):
    """H' term on the positive line. The mirror accounts for the other half delta."""
    edges = [e for e in E_EDGES if e < emax] + [emax]
    for d in (0.0, 1e-10, 1e-8, 1e-6, 1e-4, 0.003, 0.02, 0.07, 0.15, 0.35, 0.7, 1.0):
        edges.extend(p for p in (k - d, k + d) if 0 < p < emax)
    E, w = quadrature(sorted(set(edges)), n)
    a = absorptive(np.append(E, 0.0), k, params)
    slope = 0.5 / np.cosh(E / 2) ** 2
    # H_occ' = sech^2(E/2)/2 - 2 delta(E). Full occupation subtraction.
    return w @ (slope * a[:-1]) - a[-1]


def statistical_occupation(k, n):
    """Independent check using y=tanh(E/2), H'_T dE=dy on the full half line."""
    offsets = (
        -2.0,
        -1.0,
        -0.7,
        -0.3,
        -0.1,
        -0.01,
        -0.0001,
        -1e-7,
        0.0,
        1e-7,
        0.0001,
        0.01,
        0.1,
        0.3,
        0.7,
        1.0,
        2.0,
    )
    energies = E_EDGES + tuple(k + d for d in offsets)
    cuts = {np.tanh(e / 2) for e in energies if 0 < e < 18}
    y, w = quadrature(sorted(cuts | {0.0, 1.0}), n)
    a = absorptive(np.append(2 * np.arctanh(y), 0.0), k, BATH_INPUTS)
    return w @ (a[:-1] - a[-1])


def comparison():
    diffs = []
    path = shifted_path(0.9, 48.0, 24)
    for k in PROBES:
        err = occupation_terms(k, path, BATH_INPUTS) - occupation_terms(
            k, semicircle_path(k, 36), BATH_INPUTS
        )
        diff = statistical(k, 48.0, 24, BATH_INPUTS) - statistical_occupation(k, 36)
        diffs.append([*err, diff])
    worst = np.max(np.abs(diffs), axis=0)
    if not np.all(worst < 1e-8):
        raise ArithmeticError(f"Energy integration methods disagree {worst}")
    return dict(
        k_over_T=PROBES,
        max_abs_errors_before_radial_measure=dict(
            density_H=float(worst[0]), current_H=float(worst[1]), density_Hprime=float(worst[2])
        ),
    )


def integrate(kmax, emax, nk, ne, eta, free=False):
    params = (0.0, 0.0, 0.0, 0.0) if free else BATH_INPUTS
    path = shifted_path(eta, emax, ne)
    k, w = quadrature([x for x in K_EDGES if x < kmax] + [kmax], nk)
    # m^2 * d^3k/(2 pi)^3 * 2/(2 pi), with both helicities already included
    # and the negative-energy mirror supplied by the factor of two.
    measure = M * M * T * T * (w * k * k) / (2 * np.pi**3)
    nt, jz = measure @ np.array([occupation_terms(p, path, params) for p in k])
    if free:
        # Check only the spatial coefficient. No zero-width real-axis quadrature.
        omega = np.sqrt(k * k + M * M)
        J = 1 / (np.cosh(omega / 2) ** 2 * 4 * omega**2) + 1 / ((np.exp(omega) + 1) * omega**3)
        direct = np.pi * (measure @ J)
        if abs(jz - direct) > 1e-6 or abs(jz + nt) > 1e-7:
            raise ArithmeticError("Free spatial current check failed")
        return dict(contour=float(jz), radial=float(direct))
    hp = measure @ np.array([statistical(p, emax, ne, params) for p in k])
    return dict(
        kmax_T=kmax,
        emax_T=emax,
        n_k_panel=nk,
        n_E_panel=ne,
        eta_T=eta,
        K_n_H=float(nt),
        K_n_Hprime=float(hp),
        K_n=float(nt + hp),
        K_j=float(jz),
    )


def run():
    grids = [
        (32, 32, 12, 12, 0.5),
        (32, 32, 20, 12, 0.5),
        (32, 32, 20, 20, 0.5),
        (64, 32, 20, 20, 0.5),
        (128, 32, 20, 20, 0.5),
        (128, 48, 20, 20, 0.5),
        (128, 48, 20, 20, 1.0),
        (128, 48, 28, 28, 1.0),
    ]
    rows = [integrate(*args) for args in grids]
    return dict(
        definition="Fixed-kernel occupation difference. Local coefficients per color in GeV^2.",
        T_GeV=T,
        m_D_GeV=M * T,
        m_L_GeV=SM["mL"],
        m_R_GeV=SM["mR"],
        added_Gamma_L_GeV=G_L * T,
        added_Gamma_R_GeV=G_R * T,
        rows=rows,
        energy_checks=comparison(),
        free_spatial_control=integrate(*grids[-1], free=True),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path(__file__).with_name("local_current.json"))
    args = parser.parse_args()
    result = run()
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    print(json.dumps(result, indent=2))
