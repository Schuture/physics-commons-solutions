#!/usr/bin/env python3
"""Checks for PC-006101, the ordered-phase nonlinear susceptibility in d > 6.

The periodic sum selects p=0. In the field-controlled regime the tree-level
kernel there scales as H^(-2/3), where H=beta*h. A window in the infinite
system instead uses a continuum weight on the zero-field 1/p kernel.

--projection-only checks the periodic Fourier sum, the field derivatives
and the scaling along two paths. The default run also reproduces:
  * the paired Ising cumulants and the two-spin gauge average,
  * the finite-n reduced matrix and the replica-symmetric identity,
  * convergence to the truncated-model kernel and its p=0 field derivative,
  * nonzero-momentum tests with additional Landau terms,
  * comparisons with other replica contractions and the heuristic SK cutoff,
  * transforms and window integrals for specified power-law kernels.

These tests do not measure the finite-size scaling of a spin system.
"""

import argparse
import json
import math
import os
from pathlib import Path

if __name__ == "__main__":
    for variable in (
        "OMP_NUM_THREADS",
        "OPENBLAS_NUM_THREADS",
        "MKL_NUM_THREADS",
        "VECLIB_MAXIMUM_THREADS",
        "BLIS_NUM_THREADS",
        "NUMEXPR_NUM_THREADS",
    ):
        os.environ[variable] = "1"

import numpy as np
import sympy as sp
from scipy.integrate import quad, dblquad
from scipy.linalg import solve_banded
from scipy.optimize import root
from scipy.special import erf, gamma as Gamma


def build_ultrametric_q(p_sizes, q_vals):
    n = p_sizes[0]
    Q = np.zeros((n, n))
    for a in range(n):
        for b in range(n):
            if a == b:
                continue
            r_match = 0
            for r in range(len(q_vals)):
                if a // p_sizes[r] == b // p_sizes[r]:
                    r_match = r
            Q[a, b] = q_vals[r_match]
    return Q


def build_hessian(Q, p2, tau, w, u):
    n = Q.shape[0]
    pairs = [(a, b) for a in range(n) for b in range(a + 1, n)]
    m = len(pairs)
    M = np.zeros((m, m))
    for i, (a, b) in enumerate(pairs):
        M[i, i] = p2 - 2.0 * tau - 2.0 * u * Q[a, b] ** 2
        for j, (c, d) in enumerate(pairs):
            if i == j:
                continue
            s1, s2 = {a, b}, {c, d}
            if len(s1 & s2) == 1:
                x, y = list(s1 ^ s2)
                M[i, j] = -w * Q[x, y]
    return M, pairs


def build_reduced_A(p_sizes, q_vals, p2, tau, w, u):
    """Reduced longitudinal matrix of Section 2.1, including at n=0."""
    sizes = np.asarray(p_sizes, dtype=float)
    q = np.asarray(q_vals, dtype=float)
    delta = sizes[:-1] - sizes[1:]
    indices = np.arange(q.size)
    coupling = -2.0 * w * delta
    A = coupling[None, :] * q[np.minimum.outer(indices, indices)]
    # Accumulate the diagonal in the original order, including the two
    # branches excluded at r=s, to preserve compatibility with earlier data.
    base = p2 - 2.0 * tau - 2.0 * u * q**2 - 2.0 * w * (sizes[:-1] - 2.0 * sizes[1:]) * q
    terms = coupling * q
    for r in indices:
        parts = np.r_[base[r], terms[r + 1 :]]
        A[r, r] = np.cumsum(parts)[-1]
    return A


def q_sq_r(p_sizes, q, r):
    R = len(p_sizes) - 2
    val = sum((p_sizes[t] - p_sizes[t + 1]) * q[t] ** 2 for t in range(r))
    val += (p_sizes[r] - 2.0 * p_sizes[r + 1]) * q[r] ** 2
    val += sum(2.0 * (p_sizes[t] - p_sizes[t + 1]) * q[t] * q[r] for t in range(r + 1, R + 1))
    return val


def exact_chi_a2_closed(p, x0, x1, w=1.0, u=1.0):
    """
    Exact continuum closed form for chi^{alpha=2}_{fl}(p; x_0) in the truncated model
    with q(x) = q_0 on [0, x_0], q(x) = (w/(2u)) x on [x_0, x_1], q(x) = q_1 on [x_1, 1].
    """
    if not (0 <= x0 <= x1 <= 1 and p >= 0 and u > 0 and w > 0):
        raise ValueError("Expected 0 <= x0 <= x1 <= 1, p >= 0 and positive couplings.")
    p_hat = np.sqrt(u) / w * p
    if p == 0.0:
        if x0 == 0.0:
            raise ValueError("The unregulated tree response is singular at p=x0=0.")
        return u / (w * w * x0)
    a = (1.0 - x1) / p_hat
    dx = (x1 - x0) / p_hat
    # Prevent overflow in cosh/sinh for very small p_hat by dividing by cosh(dx)
    th = np.tanh(dx)
    # phi_0 / C = cosh(dx) + a sinh(dx)  -> divided by cosh(dx): 1 + a th
    # Phi(0) / C = x_0 * (cosh(dx) + a sinh(dx)) + p_hat * (sinh(dx) + a cosh(dx))
    #            -> divided by cosh(dx): x_0 * (1 + a th) + p_hat * (th + a)
    num_r = x0 * (1.0 + a * th) + p_hat * (th + a)
    den_r = p_hat * p_hat * (1.0 + a * th) + x0 * num_r
    return (u / (w * w)) * num_r / den_r


def saddle_grid(x0, x1, w, u, R):
    """Midpoint discretization of the ramp with the plateaux as whole cells."""
    slope = w / (2.0 * u)
    if x0 == x1:
        return [0.0, 1.0], [slope * x1]
    # R+1 cells including the terminal plateau and, at H>0, the initial one.
    ramp = np.linspace(x0, x1, R if x0 > 0 else R + 1)
    breaks = list(ramp) + [1.0]
    q = [slope * 0.5 * (a + b) for a, b in zip(ramp[:-1], ramp[1:])]
    q.append(slope * x1)
    if x0 > 0:
        breaks.insert(0, 0.0)
        q.insert(0, slope * x0)
    return breaks, q


def matrix_response(p, x0, x1, w, u, R):
    """Solve the reduced system directly. No use of the continuum response."""
    blocks, q = saddle_grid(x0, x1, w, u, R)
    q1 = q[-1]
    tau = w * q1 - u * q1**2
    A = build_reduced_A(blocks, q, p**2, tau, w, u)
    weights = np.diff(blocks)
    phi = np.linalg.solve(A, np.ones(len(q)))
    return float(np.dot(weights, phi) / np.sum(weights))


def um_mul_vec(p_sz, x, y):
    R = len(p_sz) - 2
    dp = np.array([p_sz[t] - p_sz[t + 1] for t in range(R + 1)])
    diag = np.dot(dp, x * y)
    off = np.zeros(R + 1)
    cs_xy = np.cumsum(dp * x * y)
    cs_x_r = np.cumsum((dp * x)[::-1])[::-1]
    cs_y_r = np.cumsum((dp * y)[::-1])[::-1]
    for r in range(R + 1):
        v = cs_xy[r - 1] if r > 0 else 0.0
        v += (p_sz[r] - 2.0 * p_sz[r + 1]) * x[r] * y[r]
        if r < R:
            v += cs_x_r[r + 1] * y[r] + cs_y_r[r + 1] * x[r]
        off[r] = v
    return diag, off


def um_mul_d(p_sz, dx, x, dy, y):
    d0, off = um_mul_vec(p_sz, x, y)
    return dx * dy + d0, off + dx * y + dy * x


def field_identities():
    """Check the saddle and differentiate its potential, with H=beta*h > 0."""
    x, t, x0, x1, w, u = sp.symbols("x t x0 x1 w u", positive=True)
    slope = w / (2 * u)
    q0, q1 = slope * x0, slope * x1
    tau = w * q1 - u * q1**2

    def moment(n):
        ramp = sp.integrate((slope * x) ** n, (x, x0, x1))
        return sp.expand(x0 * q0**n + ramp + (1 - x1) * q1**n)

    qbar = moment(1)
    # (Q^2)(x) on the lower plateau, ramp and upper plateau, respectively.
    q2lo = -2 * q0 * qbar
    q2mid = (
        -2 * slope * x * qbar
        - x0 * (slope * x - q0) ** 2
        - sp.integrate((slope * (x - t)) ** 2, (t, x0, x))
    )
    q2hi = q2mid.subs(x, x1)

    def saddle(q, q2):
        return sp.factor(-2 * tau * q - w * q2 - 2 * u * q**3 / 3)

    H2 = saddle(q0, q2lo)
    assert H2 == saddle(slope * x, q2mid) == saddle(q1, q2hi)
    assert sp.simplify(H2 - 4 * u * q0**3 / 3) == 0
    X0 = u / (w**2 * x0)
    source_ratio = sp.factor(sp.diff(qbar, x0) / sp.diff(H2, x0) / X0)

    # Evaluate the full stationary potential of Section 2 per replica.
    # Tr(Q^3)/n -> -integral q(x)(Q^2)(x) dx, including both plateaux.
    trace3 = -(x0 * q0 * q2lo + sp.integrate(slope * x * q2mid, (x, x0, x1)) + (1 - x1) * q1 * q2hi)
    potential = -H2 / 2 + tau * moment(2) / 2 - w * trace3 / 6 + u * moment(4) / 12 + H2 * qbar / 2
    H = sp.sqrt(H2)

    def dH(expr):
        return sp.factor(sp.diff(expr, x0) / sp.diff(H, x0))

    magnetization = -dH(potential)
    assert sp.simplify(magnetization - H * (1 - qbar)) == 0
    third_ratio = sp.factor(dH(dH(dH(magnetization))) / X0)
    assert source_ratio == 1
    assert third_ratio == -sp.Rational(14, 9)
    return {
        "H_squared_from_saddle": str(H2),
        "qbar_minus_qbar_zero": str(sp.factor(qbar - qbar.subs(x0, 0))),
        "dqbar_dH2_over_X0": str(source_ratio),
        "d3m_singular_dH3_over_X0": str(third_ratio),
    }


def field_collocation(p, x0, x1, w, u, ramp_cells):
    """Independent midpoint solve of the continuum equation for 0<x0<x1.

    After using the saddle identity, the nonlocal kernel is (w^2/u) min(z,y)
    with z and y clipped to [x0,x1]. Collapse each plateau to one node. For
    increasing nodes z, K_ij=min(z_i,z_j) is the product of the cumulative
    sum matrix, diag(diff(z)), and its transpose, taking z_previous=0 at
    the left boundary. K^-1 is therefore a tridiagonal difference operator.
    Apply K^-1 on the left so this check uses linear memory.
    """
    assert 0 < x0 < x1 < 1
    edges = np.linspace(x0, x1, ramp_cells + 1)
    z = np.r_[x0, 0.5 * (edges[:-1] + edges[1:]), x1]
    weights = np.r_[x0, np.diff(edges), 1.0 - x1]
    inv_dz = 1.0 / np.diff(np.r_[0.0, z])
    # [p^2 K^-1 + (w^2/u) diag(weights)] phi = K^-1 1
    band = np.zeros((3, z.size))
    band[1] = p * p * (inv_dz + np.r_[inv_dz[1:], 0.0]) + (w * w / u) * weights
    band[0, 1:] = band[2, :-1] = -(p * p) * inv_dz[1:]
    rhs = np.zeros_like(z)
    rhs[0] = inv_dz[0]
    phi = solve_banded((1, 1), band, rhs)
    return float(weights @ phi)


def check_periodic_projection():
    """Check the Fourier projection and the field law, independently of a spin simulation."""
    u = w = 1.0
    x1 = 0.4

    # A fully specified Fourier test on a small 7-dimensional torus.
    # Change every member of the first nonzero shell at fixed zero mode.
    d_fft, side = 7, 5
    shape = (side,) * d_fft
    # Also take a proper subwindow of the SAME test torus and check its
    # real-space pair counts against its normalized Fourier weights.
    width = 3
    window = np.zeros(shape)
    window[(slice(width),) * d_fft] = 1.0
    weights = np.abs(np.fft.fftn(window)) ** 2 / (window.size * window.sum())
    assert abs(weights.sum() - 1.0) < 1e-13
    assert abs(weights.flat[0] - (width / side) ** d_fft) < 1e-13
    # For side = 2*width-1 the signed displacements in a single coordinate
    # are distinct modulo side, with multiplicities width - |r|.
    assert side == 2 * width - 1
    residue = np.arange(side)
    counts = 1.0 - np.minimum(residue, side - residue) / width
    pair_weights = counts
    for _ in range(1, d_fft):
        pair_weights = np.multiply.outer(pair_weights, counts)

    fft_rows = []
    for amplitude in (1.0, 100.0):
        spectrum = np.zeros(shape)
        spectrum.flat[0] = exact_chi_a2_closed(0.0, 0.02, x1, w, u)
        for mu in range(d_fft):
            for sign in (-1, 1):
                k = [0] * d_fft
                k[mu] = sign
                spectrum[tuple(k)] = amplitude
        correlator = np.fft.ifftn(spectrum)
        residual = abs(correlator.sum() - spectrum.flat[0])
        assert residual < 1.0e-10
        window_real = float(np.sum(correlator.real * pair_weights))
        window_fourier = float(np.sum(spectrum * weights))
        assert abs(window_real - window_fourier) < 1e-11
        fft_rows.append(
            {
                "first_shell_amplitude": amplitude,
                "zero_mode": float(spectrum.flat[0]),
                "sum_over_separations": float(correlator.real.sum()),
                "abs_error": float(residual),
                "subwindow_real_sum": window_real,
                "subwindow_fourier_sum": window_fourier,
            }
        )

    # Sample the closed expression (no finite-volume data or fitted cutoff).
    # For d=10 the interior path H=L^-2 obeys L^-2.5 << H << L^-1.5.
    d = 10
    R = 100
    paths = []
    for a in (2.0, 1.5):
        rows = []
        for L in (64, 512, 4096):
            H = L ** (-a)
            q0 = (3.0 * H**2 / (4.0 * u)) ** (1.0 / 3.0)
            x0 = 2.0 * u * q0 / w
            assert 0 < x0 < x1
            pmin = 2.0 * np.pi / L
            X0 = float(exact_chi_a2_closed(0.0, x0, x1, w, u))
            Xmin = float(exact_chi_a2_closed(pmin, x0, x1, w, u))
            X0_matrix = matrix_response(0.0, x0, x1, w, u, R)
            matrix_error = abs(X0_matrix / X0 - 1.0)
            # The p=0 column is exact on this grid apart from rounding.
            # Its O(x0^2) diagonal comes from subtracting O(1) terms.
            assert matrix_error < 1.0e-6
            # Resolve the boundary layer at p_min on two meshes. These cells
            # discretize the Parisi coordinate x, not the spatial torus.
            comparison = []
            for cells in (4 * L, 16 * L):
                numerical = field_collocation(pmin, x0, x1, w, u, cells)
                comparison.append(
                    {
                        "ramp_cells": cells,
                        "Xmin_over_L": numerical / L,
                        "relative_error": abs(numerical / Xmin - 1.0),
                    }
                )
            assert comparison[1]["relative_error"] < comparison[0]["relative_error"]
            assert comparison[1]["relative_error"] < 2.0e-6
            row = {
                "L": L,
                "H": H,
                "x0": x0,
                "p_min": float(pmin),
                "H_over_lower_scale": H * L ** (d / 4.0),
                "H_over_upper_scale": H * L**1.5,
                "X0": X0,
                "X0_over_L": X0 / L,
                "X0_matrix": X0_matrix,
                "X0_matrix_relative_error": matrix_error,
                "Xmin_over_L": Xmin / L,
                "Xmin_collocation": comparison,
                "X0_times_H_to_two_thirds": X0 * H ** (2.0 / 3.0),
            }
            assert abs(row["X0_times_H_to_two_thirds"] - 6.0 ** (-1.0 / 3.0)) < 1e-12
            if a > 1.5:
                assert row["H_over_lower_scale"] > 1.0 > row["H_over_upper_scale"]
                assert L < X0 < L ** (d / 6.0)
            else:
                assert abs(row["H_over_upper_scale"] - 1.0) < 1e-12
            if rows:
                slope = np.log(X0 / rows[-1]["X0"]) / np.log(L / rows[-1]["L"])
                assert abs(slope - 2.0 * a / 3.0) < 1.0e-12
                row["two_size_X0_exponent"] = float(slope)
            rows.append(row)
        paths.append({"a_in_H_equals_L_to_minus_a": a, "rows": rows})

    return {
        "fourier_test": {
            "d": d_fft,
            "L": side,
            "x0": 0.02,
            "subwindow_side": width,
            "subwindow_weight_at_zero": float(weights.flat[0]),
            "spectrum": "X(0) at zero, stated amplitude at each of the 2d first-shell points, zero elsewhere",
            "rows": fft_rows,
        },
        **field_identities(),
        "field_paths": {
            "description": "Tree-level kernel X only, H=beta*h. Xmin is a nonzero-mode comparison.",
            "d": d,
            "u": u,
            "w": w,
            "x1": x1,
            "matrix_R": R,
            "paths": paths,
        },
    }


def integral_inv_power(A, c, lo, hi, n):
    """Integrate (A+c*t^2)^(-n) for n=2 or 3 in the auxiliary replicon integral."""
    if lo == hi:
        return 0.0
    # The recurrence divides by A. Near zero, use direct smooth quadrature.
    if abs(A) < 0.1 * c * lo**2:
        return quad(lambda t: (A + c * t**2) ** (-n), lo, hi, epsrel=1e-11)[0]
    s = math.sqrt(abs(A) / c)
    if A > 0:
        # Write the difference of arctangents as a single arctangent.
        result = math.atan(s * (hi - lo) / (s * s + lo * hi)) / (c * s)
    else:
        # The integration interval is above the root s.
        result = math.log1p(2 * s * (hi - lo) / ((hi + s) * (lo - s))) / (2 * c * s)
    # Integrate the derivative of t/(A+c*t^2)^(j-1) to increase the power.
    for j in range(2, n + 1):
        boundary = hi / (A + c * hi * hi) ** (j - 1) - lo / (A + c * lo * lo) ** (j - 1)
        result = (boundary + (2 * j - 3) * result) / (2 * (j - 1) * A)
    return result


def check_lattice_window_d7(a):
    """Sum the sampled inverse transform of exp(-a p)/p in a 7D cube.

    Drop the L-independent contact term at r=0. The Laplace integral for
    1/(a^2 + r^2)^3 factorizes over the seven coordinates. There is no
    assumed overall power of L in this calculation.
    """
    d = 7
    coefficient = np.pi**-4

    def offsite(L):
        n = np.arange(1, L, dtype=float)
        n2 = n**2
        weights = 2.0 * (1.0 - n / L)

        def integrand(v):
            # Map t in (0,infinity) to (0,1), resolving the region t~L^-2.
            t = (v / (1.0 - v) / L) ** 2
            dt = 2.0 * t / (v * (1.0 - v))
            excess = np.dot(weights, np.exp(-t * n2))
            no_origin = np.expm1(d * np.log1p(excess))
            return 0.5 * coefficient * dt * t**2 * np.exp(-a * a * t) * no_origin

        # Split at t=1 so the short-distance contribution stays resolved.
        return quad(integrand, 0.0, 1.0, points=[L / (L + 1.0)], epsabs=1e-12, epsrel=1e-12, limit=200)

    # Independently evaluate the continuum cube coefficient in Section 1.2.
    # The unregulated continuum kernel is integrable at the origin.
    def continuum(s):
        # One-dimensional integral of (1-|x|) exp(-s^2 x^2) for |x|<=1.
        factor = np.sqrt(np.pi) * erf(s) / s + np.expm1(-s * s) / (s * s)
        return coefficient * s**5 * factor**d

    limit, estimate = quad(continuum, 0, np.inf, epsabs=1e-12, epsrel=1e-12)
    rows = []
    for L in (3, 64, 256, 1024, 4096):
        value, err = offsite(L)
        rows.append(
            {"L": L, "offsite_sum": value, "quad_error_estimate": err, "offsite_sum_over_L": value / L}
        )

    # L=3 has just 5^7 different displacements, so check the integral by
    # explicitly evaluating every term of the seven-dimensional lattice sum.
    L = rows[0]["L"]
    k = np.arange(1 - L, L)
    pair_weight = 1.0 - abs(k) / L
    r2, weight = k**2, pair_weight
    for _ in range(1, d):
        r2 = np.add.outer(r2, k**2)
        weight = np.multiply.outer(weight, pair_weight)
    weight[r2 == 0] = 0.0
    direct = float(np.sum(coefficient * weight / (a * a + r2) ** 3))
    assert abs(direct - rows[0]["offsite_sum"]) < 1e-12
    assert abs(rows[-1]["offsite_sum_over_L"] / limit - 1.0) < 1e-3
    return {
        "kernel": "exp(-a*p)/p in continuum momentum, sampled at lattice separations",
        "a": a,
        "rows": rows,
        "direct_offsite_sum_L3": direct,
        "continuum_coefficient": limit,
        "continuum_quad_error_estimate": estimate,
    }


def main():
    parser = argparse.ArgumentParser(description="Check the tree-level PC-006101 calculations.")
    parser.add_argument(
        "--projection-only",
        action="store_true",
        help="print only the periodic projection checks, without writing the full data file",
    )
    args = parser.parse_args()
    projection = check_periodic_projection()
    if args.projection_only:
        print(json.dumps(projection, indent=2, allow_nan=False))
        return

    results = {"periodic_projection": projection}
    print("[0] Periodic Fourier projection, field derivatives and field paths passed.")

    # ------------------------------------------------------------------
    # 1. Check the paired part of the cumulant relation in a two-spin system
    # ------------------------------------------------------------------
    K, b1, b2 = sp.symbols("K b1 b2", real=True)
    # States (S1, S2) in {+1, -1}^2 with H = -K S1 S2 - b1 S1 - b2 S2 (beta = 1)
    Z = sum(sp.exp(K * s1 * s2 + b1 * s1 + b2 * s2) for s1 in (-1, 1) for s2 in (-1, 1))
    lnZ = sp.log(Z)
    m1 = sp.diff(lnZ, b1)
    m2 = sp.diff(lnZ, b2)
    C12 = sp.diff(lnZ, b1, b2) + m1 * m2
    # Paired cumulants in the even-multiplicity part of the response.
    GB_12 = C12**2 - 4 * m1 * m2 * C12 + 3 * m1**2 * m2**2
    diag_1 = 1 - 4 * m1**2 + 3 * m1**4
    k1122 = sp.diff(lnZ, b1, 2, b2, 2)
    k1111 = sp.diff(lnZ, b1, 4)
    diff_k1122 = float(sp.N((k1122 + 2 * GB_12).subs({K: 0.7, b1: 0.3, b2: -0.2})))
    diff_k1111 = float(sp.N((k1111 + 2 * diag_1).subs({K: 0.7, b1: 0.3, b2: -0.2})))
    # Under a gauge change at site 2, both K and b2 flip, and so does k1112.
    k1112 = sp.diff(lnZ, b1, 3, b2)
    k1112_gauge = float(
        sp.N((k1112.subs({K: 0.7, b1: 0.3, b2: 0.2}) + k1112.subs({K: -0.7, b1: 0.3, b2: -0.2})) / 2)
    )
    results["chalupa_check"] = {
        "k1122_plus_2GB_err": abs(diff_k1122),
        "k1111_plus_2diag_err": abs(diff_k1111),
        "k1112_gauge_avg_err": abs(k1112_gauge),
        "note": "Two-spin test of the paired identities and a gauge average of k1112. The gauge transformation also flips b2. This does not discard odd site multiplicities in a fixed uniform field.",
    }
    assert max(abs(diff_k1122), abs(diff_k1111), abs(k1112_gauge)) < 1e-12
    print(
        f"[1] Paired cumulants: |k1122+2GB|={abs(diff_k1122):.2e}, |k1111+2diag|={abs(diff_k1111):.2e}, |k1112_gauge|={abs(k1112_gauge):.2e}"
    )

    # ------------------------------------------------------------------
    # 2. Exact finite-n RS (SymPy) and 1RSB/2RSB brute-force Hessian vs reduced A
    # ------------------------------------------------------------------
    n_s, M1, M2 = sp.symbols("n M1 M2")
    G1, G2, G3 = sp.symbols("G1 G2 G3")
    sol_RS = sp.solve(
        [
            M1 * G1 + 2 * (n_s - 2) * M2 * G2 - 1,
            M1 * G2 + M2 * G1 + (n_s - 2) * M2 * G2 + (n_s - 3) * M2 * G3,
            M1 * G3 + 4 * M2 * G2 + 2 * (n_s - 4) * M2 * G3,
        ],
        [G1, G2, G3],
    )
    rs_chi_a0_n0 = str(sp.factor((sol_RS[G1] - sol_RS[G3]).subs(n_s, 0)))
    rs_chi_a1_n0 = str(sp.factor((sol_RS[G1] - 2 * sol_RS[G2] + sol_RS[G3]).subs(n_s, 0)))
    rs_chi_a2_n0 = str(sp.factor((sol_RS[G1] - 4 * sol_RS[G2] + 3 * sol_RS[G3]).subs(n_s, 0)))
    rs_1G1_n0 = str(
        sp.factor(
            (sol_RS[G1] + 2 * (n_s - 2) * sol_RS[G2] + (n_s - 2) * (n_s - 3) / 2 * sol_RS[G3]).subs(
                n_s, 0
            )
        )
    )
    assert rs_chi_a2_n0 == rs_1G1_n0
    assert (
        sp.simplify((sol_RS[G1] - 4 * sol_RS[G2] + 3 * sol_RS[G3]).subs(n_s, 0) - 1 / (M1 - 4 * M2)) == 0
    )

    bf_tests = {}
    for label, p_sz, qv in [
        ("1RSB_n6_p2", [6, 2, 1], [0.3, 0.7]),
        ("1RSB_n12_p3", [12, 3, 1], [0.2, 0.8]),
        ("2RSB_n8_p4_p2", [8, 4, 2, 1], [0.2, 0.5, 0.9]),
    ]:
        p2_t, tau_t, w_t, u_t = 0.7, -0.3, 1.1, 0.8
        Q_t = build_ultrametric_q(p_sz, qv)
        M_t, pairs_t = build_hessian(Q_t, p2_t, tau_t, w_t, u_t)
        G_t = np.linalg.inv(M_t)
        v1G1_bf = float(G_t.sum() / len(pairs_t))
        A_t = build_reduced_A(p_sz, qv, p2_t, tau_t, w_t, u_t)
        wts = np.array([p_sz[r] - p_sz[r + 1] for r in range(len(qv))], dtype=float)
        x_t = np.linalg.solve(A_t, np.ones(len(qv)))
        v1G1_red = float(np.dot(wts, x_t) / np.sum(wts))
        assert abs(v1G1_bf - v1G1_red) < 1e-12
        bf_tests[label] = {"bf": v1G1_bf, "reduced_A": v1G1_red, "abs_diff": abs(v1G1_bf - v1G1_red)}
        print(f"[2] {label}: |bf - A| = {abs(v1G1_bf - v1G1_red):.2e}")

    results["exact_finite_n_replica"] = {
        "RS_n0_alpha0": rs_chi_a0_n0,
        "RS_n0_alpha1": rs_chi_a1_n0,
        "RS_n0_alpha2": rs_chi_a2_n0,
        "RS_n0_1G1": rs_1G1_n0,
        "brute_force_vs_reduced_A": bf_tests,
    }

    # ------------------------------------------------------------------
    # 3. Exact continuum chi^{alpha=2}_{fl}(p; x_0) vs R-step A(p) at n=0
    # ------------------------------------------------------------------
    w, u, x1 = 1.0, 1.0, 0.4
    q1 = w / (2.0 * u) * x1
    tau = w * q1 - u * q1**2
    x0_0_rows = []
    for p in [0.5, 0.2, 0.1, 0.05, 0.02, 0.01]:
        chi_num = matrix_response(p, 0.0, x1, w, u, R=600)
        chi_cl = float(exact_chi_a2_closed(p, 0.0, x1, w, u))
        asympt = float(np.sqrt(u) / w / p)
        x0_0_rows.append(
            {
                "p": p,
                "chi_matrix": chi_num,
                "chi_DGMMZ": chi_cl,
                "chi_asympt_1_over_p": asympt,
                "rel_err_DGMMZ": abs(chi_num - chi_cl) / chi_cl,
                "p_times_chi": p * chi_num,
            }
        )
    print(
        "[3a] x0=0 (DGMMZ Eq. (28)) p=0.01: chi_num={:.5f}, DGMMZ={:.5f}, rel_err={:.2e}".format(
            x0_0_rows[-1]["chi_matrix"], x0_0_rows[-1]["chi_DGMMZ"], x0_0_rows[-1]["rel_err_DGMMZ"]
        )
    )

    # Convergence table in discretization R at p = 0.01 (x0 = 0, x1 = 0.4)
    conv_R_rows = []
    chi_cl_001 = float(exact_chi_a2_closed(0.01, 0.0, x1, w, u))
    for R_c in [100, 200, 400, 800, 1200]:
        chi_c = matrix_response(0.01, 0.0, x1, w, u, R=R_c)
        conv_R_rows.append(
            {
                "R": R_c,
                "chi": chi_c,
                "DGMMZ": chi_cl_001,
                "rel_err": abs(chi_c - chi_cl_001) / chi_cl_001,
            }
        )
    assert conv_R_rows[-1]["rel_err"] < 7e-5
    print("[3c] R-convergence at p=0.01:", [(r["R"], round(r["rel_err"], 6)) for r in conv_R_rows])

    # Truncated-model crossover at x0 > 0, including p=0 and the RS limit.
    x0_pos_rows = []
    for x0 in [0.02, 0.05, 0.4]:
        for s in [0.0, 0.5, 1.0, 2.0, 4.0]:
            p = s * x0 * w / np.sqrt(u)
            chi_num = matrix_response(p, x0, x1, w, u, R=300)
            chi_cl = float(exact_chi_a2_closed(p, x0, x1, w, u))
            ph = np.sqrt(u) / w * p
            chi_inf = float((u / (w * w)) * (ph + x0) / (ph * ph + ph * x0 + x0 * x0))
            x0_pos_rows.append(
                {
                    "x0": x0,
                    "s": s,
                    "p": p,
                    "chi_matrix": chi_num,
                    "chi_exact_closed": chi_cl,
                    "chi_scaling_x1inf": chi_inf,
                    "rel_err_exact": abs(chi_num - chi_cl) / chi_cl,
                }
            )
    max_x0_err = max(r["rel_err_exact"] for r in x0_pos_rows)
    assert max_x0_err < 5e-5
    print(f"[3b] Truncated-model closed form chi^{{a=2}}(p; x0, x1) max rel err = {max_x0_err:.2e}")

    # Infer H^2 from the first saddle equation, then use central differences.
    def h2_of_x0(xx):
        blocks, q = saddle_grid(xx, x1, w, u, R=200)
        return -2.0 * tau * q[0] - w * q_sq_r(blocks, q, 0) - (2.0 * u / 3.0) * q[0] ** 3

    def qbar_of_x0(xx):
        return (w / (2.0 * u)) * xx**2 + 0.5 * (w / (2.0 * u)) * (x1**2 - xx**2) + (1.0 - x1) * q1

    dq_dh2_check = []
    for x0_t in [0.02, 0.04, 0.08]:
        eps_x = 1e-5
        lo, hi = x0_t - eps_x, x0_t + eps_x
        dqb_dh2 = (qbar_of_x0(hi) - qbar_of_x0(lo)) / (h2_of_x0(hi) - h2_of_x0(lo))
        chi0_cl = float(exact_chi_a2_closed(0.0, x0_t, x1, w, u))
        h2 = float(h2_of_x0(x0_t))
        dq_dh2_check.append(
            {
                "x0": x0_t,
                "h2": h2,
                "h2_over_u_q0_3": h2 / (u * (w / (2 * u) * x0_t) ** 3),
                "dqbar_dh2": float(dqb_dh2),
                "chi_p0": chi0_cl,
                "ratio": float(chi0_cl / dqb_dh2),
            }
        )
    assert max(abs(r["ratio"] - 1.0) for r in dq_dh2_check) < 1e-6
    print(
        "[3d] p=0 field identity:",
        [(r["x0"], round(r["h2_over_u_q0_3"], 4), round(r["ratio"], 6)) for r in dq_dh2_check],
    )

    results["chi_a2_continuum"] = {
        "params": {"w": w, "u": u, "x1": x1, "q1": q1, "tau": tau},
        "x0_zero_table": x0_0_rows,
        "R_convergence_p001": conv_R_rows,
        "x0_positive_crossover": x0_pos_rows,
        "max_rel_err_closed_form": max_x0_err,
        "p0_field_identity": dq_dh2_check,
    }

    # ------------------------------------------------------------------
    # 4. Finite-momentum tests with q^6 and the SK quartic potential
    # ------------------------------------------------------------------
    v = 4.0

    def x_of_q(qv):
        return (2.0 * u * qv + 4.0 * v * qv**3) / w

    q1_v = float(root(lambda z: x_of_q(z[0]) - x1, [0.2]).x[0])

    def q_of_x(x):
        if x >= x1:
            return q1_v
        return float(root(lambda z: x_of_q(z[0]) - x, [x * w / (2.0 * u)]).x[0])

    R_v = 400
    xs_v = np.linspace(0.0, x1, R_v + 1)
    p_sz_v = list(xs_v) + [1.0]
    qv_v = [q_of_x(0.5 * (p_sz_v[r] + p_sz_v[r + 1])) for r in range(R_v)] + [q1_v]
    tau_v = (
        -0.5
        * (w * q_sq_r(p_sz_v, qv_v, R_v) + (2.0 * u / 3.0) * q1_v**3 + (2.0 * v / 5.0) * q1_v**5)
        / q1_v
    )
    wts_v = np.array([p_sz_v[r] - p_sz_v[r + 1] for r in range(R_v + 1)])
    q6_rows = []
    for p in [0.3, 0.1, 0.03, 0.01]:
        A_v = build_reduced_A(p_sz_v, qv_v, p * p, tau_v, w, u)
        for r in range(R_v + 1):
            A_v[r, r] -= 2.0 * v * qv_v[r] ** 4
        chi_v = float(np.dot(wts_v, np.linalg.solve(A_v, np.ones(R_v + 1))) / np.sum(wts_v))
        q6_rows.append({"p": p, "chi": chi_v, "p_times_chi": p * chi_v})
    print(
        f"[4a] Non-linear q(x) with v=4 q^6: at p=0.01, p*chi={q6_rows[-1]['p_times_chi']:.6f} (expect sqrt(u)/w=1.000000)"
    )

    # SK O(Q^4) model (all 3 quartic invariants) at beta = 1.05
    beta_sk = 1.05
    tau_sk = 0.5 * beta_sk**2 * (beta_sk**2 - 1.0)
    w_sk = beta_sk**6
    b8_sk = beta_sk**8
    R_sk = 100

    def eval_sk_poly(params):
        x1p, c0, c1, c2 = params
        if x1p <= 0.01 or x1p >= 0.99:
            return np.ones(4) * 10.0
        xs = np.linspace(0.0, x1p, R_sk + 1)
        psz = list(xs) + [1.0]
        xm = np.array([0.5 * (psz[r] + psz[r + 1]) for r in range(R_sk)] + [x1p])
        q = xm * (c0 + c1 * xm + c2 * xm**2)
        dq2, oq2 = um_mul_vec(psz, q, q)
        _, oq3 = um_mul_d(psz, 0.0, q, dq2, oq2)
        r_sk = -2.0 * tau_sk * q - w_sk * oq2 + b8_sk * (-(2.0 / 3.0) * q**3 + 2.0 * dq2 * q - oq3)
        return np.array([r_sk[R_sk // 4], r_sk[R_sk // 2], r_sk[3 * R_sk // 4], r_sk[R_sk]])

    sol_sk = root(eval_sk_poly, [0.14, 0.38, 0.0, -0.27], tol=1e-12)
    x1_sk, c0_sk, c1_sk, c2_sk = sol_sk.x
    xs_sk = np.linspace(0.0, x1_sk, R_sk + 1)
    psz_sk = list(xs_sk) + [1.0]
    xm_sk = np.array([0.5 * (psz_sk[r] + psz_sk[r + 1]) for r in range(R_sk)] + [x1_sk])
    q_sk = xm_sk * (c0_sk + c1_sk * xm_sk + c2_sk * xm_sk**2)
    dq2_sk, oq2_sk = um_mul_vec(psz_sk, q_sk, q_sk)
    _, oq3_sk = um_mul_d(psz_sk, 0.0, q_sk, dq2_sk, oq2_sk)
    max_res_sk = float(
        np.max(
            np.abs(
                -2.0 * tau_sk * q_sk
                - w_sk * oq2_sk
                + b8_sk * (-(2.0 / 3.0) * q_sk**3 + 2.0 * dq2_sk * q_sk - oq3_sk)
            )
        )
    )
    dp_sk = np.array([psz_sk[t] - psz_sk[t + 1] for t in range(R_sk + 1)])
    A0_sk = np.zeros((R_sk + 1, R_sk + 1))
    for r in range(R_sk + 1):
        A0_sk[r, r] += -2.0 * tau_sk + b8_sk * (-2.0 * q_sk[r] ** 2 + 2.0 * dq2_sk)
    for s in range(R_sk + 1):
        bs = np.zeros(R_sk + 1)
        bs[s] = 1.0
        _, w1 = um_mul_vec(psz_sk, bs, q_sk)
        _, t1 = um_mul_d(psz_sk, 0.0, bs, dq2_sk, oq2_sk)
        _, t2 = um_mul_d(psz_sk, dq2_sk, oq2_sk, 0.0, bs)
        dqb, oqb = um_mul_vec(psz_sk, q_sk, bs)
        _, t3 = um_mul_d(psz_sk, dqb, oqb, 0.0, q_sk)
        A0_sk[:, s] += -2.0 * w_sk * w1 + b8_sk * (4.0 * dp_sk[s] * q_sk[s] * q_sk - (t1 + t2 + t3))
    sk_o4_rows = []
    for p in [0.5, 0.2, 0.1, 0.05, 0.025, 0.01, 0.005]:
        chi_sk = float(
            np.dot(dp_sk, np.linalg.solve(A0_sk + p * p * np.eye(R_sk + 1), np.ones(R_sk + 1)))
            / np.sum(dp_sk)
        )
        sk_o4_rows.append({"p": p, "chi": chi_sk, "p_times_chi": p * chi_sk})
    print(
        f"[4b] SK O(Q^4) polynomial saddle (beta=1.05, max_res={max_res_sk:.2e}): at p=0.005, p*chi={sk_o4_rows[-1]['p_times_chi']:.6f}"
    )

    sk_conv_rows = []
    for R_t in [50, 100, 200]:
        xs_t = np.linspace(0.0, x1_sk, R_t + 1)
        psz_t = list(xs_t) + [1.0]
        xm_t = np.array([0.5 * (psz_t[r] + psz_t[r + 1]) for r in range(R_t)] + [x1_sk])
        q_t = xm_t * (c0_sk + c1_sk * xm_t + c2_sk * xm_t**2)
        dq2_t, oq2_t = um_mul_vec(psz_t, q_t, q_t)
        dp_t = np.array([psz_t[t] - psz_t[t + 1] for t in range(R_t + 1)])
        A0_t = np.zeros((R_t + 1, R_t + 1))
        for r in range(R_t + 1):
            A0_t[r, r] += -2.0 * tau_sk + b8_sk * (-2.0 * q_t[r] ** 2 + 2.0 * dq2_t)
        for s in range(R_t + 1):
            bs = np.zeros(R_t + 1)
            bs[s] = 1.0
            _, w1 = um_mul_vec(psz_t, bs, q_t)
            _, t1 = um_mul_d(psz_t, 0.0, bs, dq2_t, oq2_t)
            _, t2 = um_mul_d(psz_t, dq2_t, oq2_t, 0.0, bs)
            dqb, oqb = um_mul_vec(psz_t, q_t, bs)
            _, t3 = um_mul_d(psz_t, dqb, oqb, 0.0, q_t)
            A0_t[:, s] += -2.0 * w_sk * w1 + b8_sk * (4.0 * dp_t[s] * q_t[s] * q_t - (t1 + t2 + t3))
        chi_t = float(
            np.dot(dp_t, np.linalg.solve(A0_t + (0.005**2) * np.eye(R_t + 1), np.ones(R_t + 1)))
            / np.sum(dp_t)
        )
        sk_conv_rows.append({"R": R_t, "p_times_chi_at_0005": 0.005 * chi_t})
    print(
        "[4c] SK O(Q^4) R-convergence at p=0.005:",
        [(r["R"], round(r["p_times_chi_at_0005"], 6)) for r in sk_conv_rows],
    )

    results["non_truncated_checks"] = {
        "q6_v4": {"q1": q1_v, "tau": tau_v, "rows": q6_rows},
        "sk_o4_beta_1_05": {
            "x1": float(x1_sk),
            "c0": float(c0_sk),
            "c1": float(c1_sk),
            "c2": float(c2_sk),
            "max_sp_res": max_res_sk,
            "rows": sk_o4_rows,
            "R_convergence_p0005": sk_conv_rows,
        },
    }

    # ------------------------------------------------------------------
    # 5. Contrast: MAS (1/p^4), R-sector integral (1/p^3), single-valley (-x1/((2-x1)p^2)),
    #    Sheppard M>0 three-replica moment only, and ABMM zero-mode (K ~ N^{1/6})
    # ------------------------------------------------------------------
    c = w * w / (4.0 * u)
    mas_rows = []
    for p in [0.1, 0.03, 0.01]:
        ph = np.sqrt(u) / w * p
        I2, _ = dblquad(
            lambda ell, k: 8 * c * c / (p * p + c * (k * k + ell * ell)) ** 3, 0, x1, 0, x1, epsrel=1e-9
        )
        I1, _ = quad(lambda k: -2 * c / (p * p + c * (k * k + x1 * x1)) ** 2, 0, x1, epsrel=1e-9)
        G11_00 = float(I2 - 2 * I1 + 1.0 / (p * p + 2 * c * x1 * x1))
        pred = float((np.pi / 4.0) * (u / (w * w)) / ph**4)
        mas_rows.append({"p": p, "G11_00": G11_00, "asympt_pi4_ph4": pred, "ratio": G11_00 / pred})
    print(
        f"[5a] MAS G_{{1,1}}^{{0,0}}(p=0.01) ratio to (pi/4) u/(w^2 p_hat^4) = {mas_rows[-1]['ratio']:.6f}"
    )

    # Replicon part only, I_R(p) = int_0^{x1} dx _R G_{1,1}^{x,x}(p).
    def R_G11_xx(x, p):
        p2 = p * p

        I2, _ = quad(
            lambda k: 8 * c * c * integral_inv_power(p2 + c * (k * k - 2 * x * x), c, x, x1, 3),
            x,
            x1,
            epsrel=1e-8,
            epsabs=1e-12,
        )
        I1 = -2 * c * integral_inv_power(p2 + c * (x1 * x1 - 2 * x * x), c, x, x1, 2)
        return I2 - 2 * I1 + 1.0 / (p2 + 2 * c * (x1 * x1 - x * x))

    ir_rows = []
    for p in [0.08, 0.04, 0.02, 0.01, 0.005]:
        ph = np.sqrt(u) / w * p
        a1, _ = quad(lambda x: R_G11_xx(x, p), 0.0, min(x1, 5 * ph), epsrel=1e-6)
        a2, _ = (
            quad(lambda x: R_G11_xx(x, p), min(x1, 5 * ph), x1, epsrel=1e-6)
            if 5 * ph < x1
            else (0.0, 0.0)
        )
        tot = float(a1 + a2)
        ir_rows.append(
            {
                "p": p,
                "I_R": tot,
                "ph3_IR": float(tot * ph**3 * (w * w / u)),
                "ph4_IR": float(tot * ph**4 * (w * w / u)),
            }
        )
    print("[5a2] R-sector integral p_hat^3 * I_R:", [(r["p"], round(r["ph3_IR"], 5)) for r in ir_rows])

    # Fixed innermost block in 1RSB. Compare the 1,-4,3 combination with the block row sum.
    p2_s, w_s, q1_s, x1_s = sp.symbols("p2 w q1 x1", positive=True)
    A3 = sp.Matrix(
        [
            [p2_s - 2 * w_s * q1_s, 2 * (x1_s - 2) * (-w_s * q1_s), 0],
            [-w_s * q1_s, p2_s - w_s * q1_s * x1_s, (x1_s - 3) * (-w_s * q1_s)],
            [0, -4 * w_s * q1_s, p2_s - 2 * w_s * q1_s * x1_s + 6 * w_s * q1_s],
        ]
    )
    gsol = A3.inv() * sp.Matrix([1, 0, 0])
    sv_G_par = sp.factor(gsol[0] - 4 * gsol[1] + 3 * gsol[2])
    sv_G_perp = sp.factor(gsol[0] - 2 * gsol[1] + gsol[2])
    sv_G_blockL = sp.factor(gsol[0] + 2 * (x1_s - 2) * gsol[1] + (x1_s - 2) * (x1_s - 3) / 2 * gsol[2])
    p2_par_limit = sp.factor(sp.limit(p2_s * sv_G_par, p2_s, 0))
    assert sp.simplify(p2_par_limit + x1_s / (2 - x1_s)) == 0
    sv_p2_par_lim = str(p2_par_limit)
    print(
        f"[5b] 1RSB same-block: G_perp={sv_G_perp}, G_blockL={sv_G_blockL}, lim(p^2 G_par)={sv_p2_par_lim}"
    )

    # Discretized DKT Eq. (89) for the same-block function at x=x1=0.4.
    def solve_Fk_x1(p, N=250):
        p2 = p * p
        edges = np.linspace(0.0, x1, N + 1)
        xs = list(0.5 * (edges[:-1] + edges[1:])) + [x1]
        wts = list(0.5 * (edges[1:] - edges[:-1])) + [0.5 * x1 + (1.0 - x1)]
        xs = np.array(xs)
        wts = np.array(wts)
        Lams = p2 + c * (x1 * x1 - xs * xs)
        qs = (w / (2.0 * u)) * xs
        Qmin = np.minimum.outer(qs, qs)
        K = np.eye(len(xs)) + (2.0 * w / Lams[:, None]) * (Qmin * wts[None, :])
        RHS = 4.0 * w * Qmin / (Lams[:, None] * Lams[None, :])
        return float(np.linalg.solve(K, RHS)[-1, -1])

    sv_full_rows = []
    for p in [0.3, 0.1, 0.03, 0.01]:
        Fx1 = solve_Fk_x1(p, N=300)
        G_par = 1.0 / (p * p) - 0.5 * Fx1
        sv_full_rows.append({"p": p, "p2_G_par": float(p * p * G_par), "pred": float(-x1 / (2.0 - x1))})
    sv_conv_rows = []
    for N_c in [100, 200, 400, 800]:
        Fx1_c = solve_Fk_x1(0.01, N=N_c)
        sv_conv_rows.append(
            {"N": N_c, "p2_G_par_at_001": float(0.01**2 * (1.0 / 0.01**2 - 0.5 * Fx1_c))}
        )
    print(
        f"[5c] Full-RSB same-block p=0.01: p^2 G_par={sv_full_rows[-1]['p2_G_par']:.6f} (pred -x1/(2-x1)={-x1 / (2 - x1):.6f})"
    )
    print(
        "[5c-conv] N-convergence at p=0.01:",
        [(r["N"], round(r["p2_G_par_at_001"], 6)) for r in sv_conv_rows],
    )

    # Gaussian signs for three replicas only. No inference about the four-replica moment.
    R_sh = 80
    p_sh = list(np.linspace(0.0, x1, R_sh + 1)) + [1.0]
    q_sh = [0.5 * (p_sh[r] + p_sh[r + 1]) for r in range(R_sh)] + [x1]
    s_sh = [2.0 / np.pi * np.arcsin(min(1.0, qv / x1)) for qv in q_sh]
    q12q13 = 0.0
    q12q13_sh = 0.0
    tot_p = 0.0
    for r in range(R_sh + 1):
        w1 = (p_sh[r] - p_sh[r + 1]) * (p_sh[r] - 2.0 * p_sh[r + 1]) / 2.0
        tot_p += w1
        q12q13 += w1 * q_sh[r] ** 2
        q12q13_sh += w1 * s_sh[r] * q_sh[r] ** 2
        for t in range(r + 1, R_sh + 1):
            w2 = (p_sh[r] - p_sh[r + 1]) * (p_sh[t] - p_sh[t + 1]) / 2.0
            tot_p += 3.0 * w2
            q12q13 += w2 * (q_sh[r] ** 2 + 2.0 * q_sh[r] * q_sh[t])
            q12q13_sh += w2 * (s_sh[t] * q_sh[r] ** 2 + 2.0 * s_sh[r] * q_sh[r] * q_sh[t])
    q_avg = sum((p_sh[r + 1] - p_sh[r]) * q_sh[r] for r in range(R_sh + 1))
    q2_avg = sum((p_sh[r + 1] - p_sh[r]) * q_sh[r] ** 2 for r in range(R_sh + 1))
    assert abs(tot_p - 1.0) < 1e-12
    assert abs(q12q13 - 0.5 * (q2_avg + q_avg**2)) < 1e-12
    print(
        f"[5d] Sheppard M>0 (R={R_sh}, x1={x1}): tot_p={tot_p:.8f}, <q12 q13>={q12q13:.6f}, <q12 q13>_M>0={q12q13_sh:.6f}, deficit={q12q13 - q12q13_sh:.6f}"
    )

    # Illustrative rounding of the p=0 kernel. p_eff^2 represents an assumed
    # self-energy in the inverse propagator, not an external momentum.
    abmm_rows = []
    for N in [1000, 10000, 100000, 1000000]:
        p_eff = N ** (-1.0 / 6.0)
        x0_eff = 0.4 * N ** (-1.0 / 6.0)
        chi_z = float(exact_chi_a2_closed(p_eff, x0_eff, x1, w, u))
        abmm_rows.append(
            {
                "N": N,
                "p_eff": p_eff,
                "x0_eff": x0_eff,
                "chi_zero_mode": chi_z,
                "chi_over_N16": chi_z / N ** (1.0 / 6.0),
            }
        )
    print(
        f"[5e] Heuristic ABMM zero mode: chi/N^(1/6) = {[round(r['chi_over_N16'], 4) for r in abmm_rows]}"
    )

    results["contrasts"] = {
        "MAS_G11_00": mas_rows,
        "R_sector_integral_IR": ir_rows,
        "single_valley_1RSB": {
            "G_perp": str(sv_G_perp),
            "G_blockL": str(sv_G_blockL),
            "G_par": str(sv_G_par),
            "lim_p2_G_par": sv_p2_par_lim,
        },
        "single_valley_full_RSB": {"rows": sv_full_rows, "N_convergence_p001": sv_conv_rows},
        "sheppard_M_pos": {
            "R": R_sh,
            "x1": x1,
            "tot_prob": tot_p,
            "q12q13_exact": q12q13,
            "q12q13_analytic": 0.5 * (q2_avg + q_avg**2),
            "q12q13_M_pos": q12q13_sh,
            "deficit": q12q13 - q12q13_sh,
        },
        "abmm_zero_mode_heuristic": abmm_rows,
    }

    # ------------------------------------------------------------------
    # 6. Seeded Monte Carlo for continuum window integrals of trial kernels.
    # The powers of W are already factored out in the scaled variables.
    # Keep the original JSON key qmc_rows for backward compatibility.
    # ------------------------------------------------------------------
    rng = np.random.default_rng(2026)
    d = 7
    M_mc = 60000
    S_d = 2.0 * np.pi ** (d / 2.0) / Gamma(d / 2.0)
    log_lo, log_hi = np.log(1e-3), np.log(50.0)

    def mc_window(gam, log_fac=False, W=200.0):
        t = rng.uniform(log_lo, log_hi, M_mc)
        r = np.exp(t)
        u_dir = rng.normal(0.0, 1.0, (M_mc, d))
        u_dir /= np.linalg.norm(u_dir, axis=1, keepdims=True)
        q_vec = u_dir * r[:, None]
        sinc2 = np.prod((np.sin(0.5 * q_vec) / (0.5 * q_vec)) ** 2, axis=1)
        integ = S_d * (r ** (d - gam)) * sinc2 / (2.0 * np.pi) ** d * (log_hi - log_lo)
        if log_fac:
            integ = integ * np.log(W / r)
        return float(np.mean(integ)), float(np.std(integ) / np.sqrt(M_mc))

    qmc_rows = []
    for gam, name, lf in [
        (1, "G_B_DGMMZ_1_over_p", False),
        (2, "G_B_single_valley_1_over_p2", False),
        (3, "chi_alpha0_log_over_p3", True),
        (4, "C_MAS_Read_1_over_p4", False),
    ]:
        i100, e100 = mc_window(gam, lf, W=100.0)
        i400, e400 = mc_window(gam, lf, W=400.0)
        eff_exp = float(np.log((4.0**gam) * (i400 / i100)) / np.log(4.0))
        qmc_rows.append(
            {
                "observable": name,
                "gamma": gam,
                "I_W100": i100,
                "err_W100": e100,
                "I_W400": i400,
                "err_W400": e400,
                "eff_W_exponent": eff_exp,
            }
        )
        print(
            f"[6] d=7 window {name:30s}: I(100)={i100:.5f}+/-{e100:.5f}, I(400)={i400:.5f}+/-{e400:.5f}, W-exp={eff_exp:.4f}"
        )

    # Analytic regulated transform for e^(-a p)/p in d=7.
    nu = d / 2.0 - 1.0
    a_uv = 0.2
    r_chk = 40.0
    Gr_40 = (
        (2 * np.pi) ** (-d / 2.0)
        * r_chk ** (1 - d / 2.0)
        * (2**nu)
        * Gamma(nu + 0.5)
        / np.sqrt(np.pi)
        * r_chk**nu
        / (a_uv**2 + r_chk**2) ** (nu + 0.5)
    )
    coeff_exact = float(Gamma((d - 1) / 2.0) / (2.0 * np.pi ** (d / 2.0) * Gamma(0.5)))
    lattice = check_lattice_window_d7(a_uv)
    print(
        "[6] Offsite cube sums / L:",
        [(r["L"], round(r["offsite_sum_over_L"], 7)) for r in lattice["rows"]],
    )
    results["d7_window_and_hankel"] = {
        "lattice_offsite": lattice,
        "qmc_rows": qmc_rows,
        "mc_note": "The original qmc_rows key denotes ordinary seeded Monte Carlo for rescaled window integrals over 1e-3 < |q| < 50. The powers are inputs to that diagnostic.",
        "hankel_d7_gamma1_r40_times_r6": float(Gr_40 * r_chk**6),
        "hankel_d7_gamma1_exact_coeff": coeff_exact,
    }

    output = Path(__file__).resolve().with_name("verification_data.json")
    output.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"\nSaved {output.name} beside the script.")


if __name__ == "__main__":
    main()
