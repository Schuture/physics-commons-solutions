#!/usr/bin/env python3
"""Optional check of the characteristic triangle in linearized_bound.md.

Compare (C) on a Fourier grid in m with the exact-coefficient scalar ODE
integrated by DOP853. We evolve both in s = 2 - t. The PDE grid is periodic
on [-1,1], outside the backward triangles in this comparison. Each error
is a maximum over grid points with |m| <= 1/8 at s = 1/K. The argument
for (7.8) is analytic and does not use these samples.

Run python3 -B verify_patch.py > patch_output.txt with NumPy and SciPy.
"""
import numpy as np
from scipy.integrate import solve_ivp


def step(x):
    result = np.zeros_like(x)
    mask = x > 0
    result[mask] = np.exp(-1 / x[mask])
    return result


def cutoff(x, plateau, outer):
    z = (np.abs(x) - plateau) / (outer - plateau)
    a, b = step(z), step(1 - z)
    return b / (a + b)


def p(r):
    return cutoff(r, 1/2, 7/8) * (np.pi/2 + r)


def compare(K, N):
    s0, target = 1/8, 1/K
    result = solve_ivp(
        lambda s, y: (y[1], -(K*np.sin(s))**2 * y[0]),
        (0., s0), (1., 0.), method="DOP853", t_eval=(target, s0),
        rtol=5.e-13, atol=1.e-14,
    )
    if not result.success:
        raise ArithmeticError(result.message)
    u_expected, du_expected = result.y[:, 0]
    u_initial, du_initial = result.y[:, 1]
    m = np.linspace(-1., 1., N, endpoint=False)
    envelope = cutoff(m, 1/4, 23/64)
    state = np.stack((u_initial * envelope, du_initial * envelope))
    freq2 = -(2*np.pi*np.fft.rfftfreq(N, d=2./N))**2

    def rhs(s, values):
        phi = 0.5 * (p(m-s) + p(-m-s))
        d2 = np.fft.irfft(freq2 * np.fft.rfft(values[0]))
        return np.stack((values[1], d2 - (K*np.cos(phi))**2 * values[0]))

    # Advance the cut-off data from s0 back to target using classical RK4.
    steps = int(np.ceil((s0 - target) / min(0.22*2/N, 1.2/K)))
    ds = (target - s0) / steps
    for n in range(steps):
        s = s0 + n*ds
        a = rhs(s, state)
        b = rhs(s + ds/2, state + ds*a/2)
        c = rhs(s + ds/2, state + ds*b/2)
        d = rhs(s + ds, state + ds*c)
        state += (ds/6) * (a + 2*b + 2*c + d)

    interior = np.abs(m) <= 1/8
    w = K*np.sin(s0)
    energy = du_initial**2 / w + w*u_initial**2
    error = np.max(np.abs(state[0, interior] - u_expected))
    slope_error = np.max(np.abs(state[1, interior] - du_expected)) / K
    if not np.all(np.isfinite((energy, error, slope_error))):
        raise ArithmeticError("Nonfinite numerical solution")
    print(f"K {K:4d} N {N:4d} u(1/K) {u_expected:.12f} "
          f"E0(s0)/sqrt(K) {energy / K**.5:.9f} "
          f"maxerr {error:.5e} maxerr_s/K {slope_error:.5e}", flush=True)


if __name__ == "__main__":
    for K in (256, 512, 1024):
        for N in (512, 1024, 2048):
            compare(K, N)
