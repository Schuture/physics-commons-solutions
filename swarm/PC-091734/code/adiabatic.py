"""Numerical checks of the frame and the lifted spectrum in Appendix H.
Illustrative choices of strength and speed, independent of the analytic constants.
"""
from itertools import product
from math import factorial
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

M = 4.
n = 4
kappa = 0.35
sf = 1.5*M
# CDF of a sum of unequal-width boxes, by inclusion-exclusion on half its range.
widths = 0.045*M/np.arange(1, n+4, dtype=np.longdouble)
assert widths.sum() < M/8
offsets = np.array(list(product((0, 1), repeat=len(widths))))
signs = (-1)**offsets.sum(axis=1)
grid = np.linspace(0, float(widths.sum())/2, 1201)
u = np.maximum(0, grid[:, None] - offsets@widths)**len(widths)
cdf = u @ signs/(np.prod(widths)*factorial(len(widths)))
assert abs(cdf[-1] - 0.5) < 1e-11
ramp = CubicSpline(grid, np.array(cdf, dtype=float))
half = grid[-1]


def window(s):
    z = min(s, sf-s)-M/16
    if z >= half:
        return 1.
    if z <= -half:
        return 0.
    return float(ramp(half+z) if z <= 0 else 1.-ramp(half-z))


xi = M*np.array([1., 1., 1.25, 1.8, 2., 2.])
a = np.array([1., 2., 1., 1.6, 2., 1.])
phi = np.array([0., .9, -.47, 2.31, 3.52, np.pi/2])
angles = [1, 3, 7]
for depth in angles:
    # Mode cutoff from -depth to depth. Inspect the two eigenvalues near zero.
    gap, shift = np.inf, 0.
    for s in np.linspace(0, sf, 121):
        for x, amp in zip(xi, a):
            g = amp*kappa*window(s)/2
            delta = .75*M+s-x
            h0 = np.array([[-delta/2, g], [g, delta/2]])
            m = 2*depth+1
            K = np.kron(np.diag(2*x*np.arange(-depth, depth+1)), np.eye(2))
            K += np.kron(np.eye(m), h0)
            lower = np.kron(np.eye(m, k=-1), np.array([[0., 0.], [g, 0.]]))
            vals = np.linalg.eigvalsh(K + lower + lower.T)
            d = kappa+abs(delta)
            E = np.hypot(delta/2, g)
            gap = min(gap, min(vals[m]-vals[m-1], vals[m+1]-vals[m])/d)
            shift = max(shift, abs(E-vals[m])/d)
    print(f'modes +/-{depth}  min scaled gap {gap:.7g}  max scaled shift {shift:.7g}')
    assert gap > 0.3 and shift < 0.1

for speed in [.05, .025, .0125]:
    # Evolve the physical equation and exact rotating-frame equation separately.
    def rhs(t, y):
        s = t*speed
        delta = .75*M+s-xi
        angle = .75*M*t+.5*t*s
        theta = xi*t+phi
        g = a*kappa*window(s)/2
        field = 2*g*np.cos(theta)*np.exp(1j*angle)
        coupling = g*(1+np.exp(2j*theta))
        p, q, x, z = y.reshape((4, -1))
        return -1j*np.concatenate((np.conj(field)*q, field*p, -delta*x/2+np.conj(coupling)*z,
                                   coupling*x+delta*z/2))

    y0 = np.zeros((4, len(a)), dtype=complex)
    y0[[0, 2], :] = 1
    sol = solve_ivp(rhs, (0, sf/speed), y0.ravel(), rtol=2e-10, atol=2e-12, method='DOP853')
    assert sol.success
    p, q, x, z = sol.y[:, -1].reshape(4, -1)
    norm = np.max(abs(abs(p)**2+abs(q)**2-1))
    err = np.max(abs(abs(p)-abs(x)))
    print(f'v {speed}  max failure {max(abs(p)**2):.8g}  frame difference {err:.2g}  norm drift {norm:.2g}')
    assert norm < 2e-7 and err < 2e-7
