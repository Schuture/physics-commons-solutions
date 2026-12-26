#!/usr/bin/env python3
"""Independent derivative checks for the revised numerical implementation.

Use python3 -B verify_linearization.py with the same NumPy/SciPy environment
as verify_mbi.py. No saved data files are read or changed.
"""

import numpy as np
import verify_mbi as v


def check_rhs(profile, rotation, ky):
    """Compare linear_rhs to (5.1),(5.5),(5.7) evaluated with dense matrices.

    The perturbation values and gradients are sampled at y=z=0. Differentiate
    in real and imaginary parts separately. This checks the linearization of
    the evolution formulas without imposing constraints on the test array.
    """
    grid = v.Grid(64)
    K = 20
    t = 1.39
    rng = np.random.default_rng(109)
    y = rng.standard_normal((14, grid.N)) + 1j * rng.standard_normal((14, grid.N))
    dm = grid.dm1(y)
    dy = 1j * ky * y
    dz = 1j * K * y
    args = v.PROFILES[profile]
    U, Um, Ut = v.plane(grid.m, t, *args, rotation=rotation)
    # Independently differentiate the exact background values.
    eps = 1.0e-5
    dUm = (
        v.plane(grid.m + eps, t, *args, rotation)[0]
        - v.plane(grid.m - eps, t, *args, rotation)[0]
    ) / (2 * eps)
    dUt = (
        v.plane(grid.m, t + eps, *args, rotation)[0]
        - v.plane(grid.m, t - eps, *args, rotation)[0]
    ) / (2 * eps)
    assert max(abs(dUm - Um).max(), abs(dUt - Ut).max()) < 1.0e-7

    def nonlinear(scale, component):
        # a is the state. b,c,d are its m,y,z derivatives. The value
        # of X itself is absent from the RHS, so only its derivatives matter.
        a, b, c, d = [scale * component(s) for s in (y, dm, dy, dz)]
        a[:10] += U
        a[11] += 1
        b[:10] += Um
        b[10] += U[0]
        out = np.zeros_like(a)
        # Dense equation (5.5) with the three matrices (5.6).
        for i in range(grid.N):
            A = v.A_matrices(a[:10, i], b[10, i], c[10, i], d[10, i], *a[11:, i])
            grads = np.array([b[:10, i], c[:10, i], d[:10, i]])
            out[:10, i] = -np.einsum("aij,aj->i", A, grads) / a[11, i]
        out[:10] -= a[2] * c[:10] + a[3] * d[:10]
        out[10] = a[1] - a[2] * c[10] - a[3] * d[10]
        for j in (11, 12, 13):
            out[j] = -a[j] * (c[2] + d[3]) - a[2] * c[j] - a[3] * d[j]
        # Mixed X derivatives cancel in (5.7).
        out[12] += d[8] + d[7] * c[10] - c[9] - c[7] * d[10]
        out[13] += c[6] + c[4] * d[10] - d[5] - d[4] * c[10]
        return out

    def derivative(e):
        def central(op):
            return (nonlinear(e, op) - nonlinear(-e, op)) / (2 * e)

        return central(np.real) + 1j * central(np.imag)

    # Eliminate the common second-order term in the centered differences.
    delta = grid.filter((4 * derivative(eps / 2) - derivative(eps)) / 3)
    target = v.linear_rhs(grid, K, ky, *args, rotation=rotation)(t, y)
    err = np.max(np.abs(delta - target))
    print(profile, rotation, ky, "full-matrix derivative max discrepancy", err, flush=True)
    assert err < 1.0e-7


def check_init(profile, rotation, ky, mode):
    """Differentiate the physical normalization by the complex-step method."""
    grid = v.Grid(512)
    K = 20
    U = v.plane(grid.m, 0, *v.PROFILES[profile], rotation=rotation)[0]
    g = np.exp(-((grid.m / 0.12) ** 2))
    dh = grid.dm1(g) / K
    tau = U[0]
    dB = np.zeros((3, grid.N), dtype=complex)
    dD = dB.copy()
    if mode == "dd1":
        dD[0], dD[2] = -1j * g, dh / tau
    else:
        dB[0], dB[2] = -1j * g, dh / tau
        dD[0], dD[1] = 1j * (ky / K) * g, -dh / tau

    # Since the fields depend on real B,D analytically here, a complex
    # step (without conjugates in w) gives the directional derivative.
    def diff(component):
        h = 1.0e-23
        B = U[4:7] / tau + 1j * h * component(dB)
        D = U[7:10] / tau + 1j * h * component(dD)
        P = np.cross(D, B, axis=0)
        w = np.sqrt(1 + (B**2 + D**2 + P**2).sum(axis=0))
        val = np.vstack([1 / w, P / w, B / w, D / w, 0 * w, tau * w, B[0], D[0]])
        return val.imag / h

    trial = diff(np.real) + 1j * diff(np.imag)
    exact = v.initial_state(grid, K, ky, mode, U)
    err = np.max(np.abs(trial - exact))
    print(
        profile, rotation, mode, "complex-step initialization max discrepancy", err, flush=True
    )
    assert err < 1.0e-12


if __name__ == "__main__":
    for args in [
        ("sym_pol", 0, 0, "dd1"),
        ("asym_pol", 0, 0, "db1"),
        ("sym_pol", 0, 10, "full3d"),
        ("sym_pol", 0.8, 10, "full3d"),
    ]:
        check_init(*args)
        check_rhs(*args[:3])
