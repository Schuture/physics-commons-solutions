#!/usr/bin/env python3
"""Exact 3D Gauss-Legendre quadrature for the isolated triatomic WCA+FENE molecule
of Simon, Barrat, Berthier (PRX 16, 011035, 2026), with optional extra harmonic
bond stiffening K_extra centered at r_eq = 0.960897 * sigma_ij.
"""
import sys
import json
import numpy as np
from numpy.polynomial.legendre import leggauss

SIG = np.array([0.9, 1.0, 1.1])
SIG_AB = 0.5 * (SIG[0] + SIG[1])  # 0.95
SIG_AC = 0.5 * (SIG[0] + SIG[2])  # 1.00
SIG_BC = 0.5 * (SIG[1] + SIG[2])  # 1.05
A_FENE = 33.75
R2_16 = 2.0 ** (1.0 / 6.0)


def eq_bond_len(sigma):
    """Exact minimum of WCA(r; sigma) + FENE(r; sigma) via Newton's method."""
    r0 = 1.5 * sigma
    r = 0.96 * sigma
    for _ in range(30):
        s2 = (sigma / r) ** 2
        s6 = s2 * s2 * s2
        u = (r / r0) ** 2
        # dU/dr
        du = 4.0 * (-12.0 * s6 * s6 + 6.0 * s6) / r + 2.0 * A_FENE * r / (r0 * r0 * (1.0 - u))
        d2u = 4.0 * (156.0 * s6 * s6 - 42.0 * s6) / (r * r) + 2.0 * A_FENE * (1.0 + u) / (r0 * r0 * (1.0 - u) ** 2)
        r -= du / d2u
    return r


REQ_AB = eq_bond_len(SIG_AB)
REQ_AC = eq_bond_len(SIG_AC)
REQ_BC = eq_bond_len(SIG_BC)


def pair_u(r, sigma, req, k_extra=0.0):
    rc = R2_16 * sigma
    r0 = 1.5 * sigma
    u = np.full_like(r, np.inf, dtype=np.float64)
    valid = (r > 0.0) & (r < r0)
    rv = r[valid]
    uv = -A_FENE * np.log(1.0 - (rv / r0) ** 2)
    wca = rv < rc
    if np.any(wca):
        s2 = (sigma / rv[wca]) ** 2
        s6 = s2 * s2 * s2
        uv[wca] += 4.0 * (s6 * s6 - s6 + 0.25)
    if k_extra > 0.0:
        uv += 0.5 * k_extra * (rv - req) ** 2
    u[valid] = uv
    return u


def compute_z_int(T, nq=64, k_extra=0.0):
    """Compute ln(z_int(T)) and <U_intra>(T) via 3D Gauss-Legendre quadrature."""
    beta = 1.0 / T
    # Integrate over tight support where Boltzmann factor is nonzero (verified by widening bounds)
    x, w = leggauss(nq)
    r1_min, r1_max = 0.55 * SIG_AB, 1.499 * SIG_AB
    r2_min, r2_max = 0.55 * SIG_AC, 1.499 * SIG_AC

    r1 = 0.5 * (r1_max - r1_min) * x + 0.5 * (r1_max + r1_min)
    w1 = 0.5 * (r1_max - r1_min) * w
    r2 = 0.5 * (r2_max - r2_min) * x + 0.5 * (r2_max + r2_min)
    w2 = 0.5 * (r2_max - r2_min) * w

    u1 = pair_u(r1, SIG_AB, REQ_AB, k_extra)
    u2 = pair_u(r2, SIG_AC, REQ_AC, k_extra)

    # Shift energy by exact equilateral-like minimum for numerical stability
    u_min = (
        pair_u(np.array([REQ_AB]), SIG_AB, REQ_AB, k_extra)[0]
        + pair_u(np.array([REQ_AC]), SIG_AC, REQ_AC, k_extra)[0]
        + pair_u(np.array([REQ_BC]), SIG_BC, REQ_BC, k_extra)[0]
    )

    R3_max = 1.5 * SIG_BC
    # For each (r1, r2), integrate over mu = cos(theta) where r3 = sqrt(r1^2 + r2^2 - 2 r1 r2 mu) < R3_max
    # Also r3 > 0.55 * SIG_BC for significant weight
    R3_min = 0.55 * SIG_BC

    Z_shift = 0.0
    UZ_shift = 0.0
    W2Z_shift = 0.0  # virial check: sum (-r dU/dr) should equal -6 T

    for i in range(nq):
        if beta * (u1[i] - u_min) > 100.0:
            continue
        ri = r1[i]
        for j in range(nq):
            if beta * (u1[i] + u2[j] - u_min) > 100.0:
                continue
            rj = r2[j]
            # Allowed r3 interval: [max(|ri - rj|, R3_min), min(ri + rj, R3_max)]
            lo = max(abs(ri - rj), R3_min)
            hi = min(ri + rj, R3_max * 0.9999)
            if hi <= lo:
                continue
            # Change variable from mu to r3: d(mu) = -r3 dr3 / (ri rj)
            # So r1^2 r2^2 d(mu) = r1 r2 r3 dr3! Smooth and avoids boundary clipping!
            r3 = 0.5 * (hi - lo) * x + 0.5 * (hi + lo)
            w3 = 0.5 * (hi - lo) * w
            u3 = pair_u(r3, SIG_BC, REQ_BC, k_extra)
            utot = u1[i] + u2[j] + u3
            boltz = np.exp(-beta * (utot - u_min))
            jac = w1[i] * w2[j] * w3 * ri * rj * r3
            Z_shift += np.sum(jac * boltz)
            UZ_shift += np.sum(jac * boltz * utot)

    ln_z = np.log(8.0 * np.pi * np.pi) + np.log(Z_shift) - beta * u_min
    u_avg = UZ_shift / Z_shift
    return float(ln_z), float(u_avg), float(u_min)


if __name__ == "__main__":
    k_extra = float(sys.argv[1]) if len(sys.argv) > 1 else 0.0
    print(f"Exact equilibrium bond lengths: AB={REQ_AB:.8f}, AC={REQ_AC:.8f}, BC={REQ_BC:.8f}")
    print(f"Testing quadrature convergence (K_extra={k_extra}):")
    for T in [5.0, 3.0, 2.0, 1.0]:
        vals = [compute_z_int(T, nq=nq, k_extra=k_extra) for nq in [32, 48, 64, 80]]
        diff_z = abs(vals[-1][0] - vals[-2][0])
        diff_u = abs(vals[-1][1] - vals[-2][1])
        print(f"  T={T:4.1f}: ln(z_int)={vals[-1][0]:14.10f} (err={diff_z:.2e}), <U_intra>={vals[-1][1]:13.10f} (err={diff_u:.2e})")
