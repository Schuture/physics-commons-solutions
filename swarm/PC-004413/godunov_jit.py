"""Optional single-thread assembly of the same Godunov step as parisi_exact.

Only the formation of the Newton system is compiled. Use the same tridiagonal
LAPACK driver as scipy.linalg.solve_banded with one band on either side.
No fast-math transformations or parallel loops.
"""
import numpy as np
from numba import njit
from scipy.linalg.lapack import dgtsv


@njit
def _system(out, f, rhs, inv_d, ap, am, dt, y):
    """Fill lower, diagonal, upper and negative residual, returning its norm."""
    n = len(f)
    high = 0.0
    for i in range(n):
        left = max(i - 1, 0)
        right = min(i, n - 2)
        pL = (f[left + 1] - f[left]) * inv_d[left]
        pR = (f[right + 1] - f[right]) * inv_d[right]
        if max(0.0, pR) >= max(0.0, -pL):
            gp_R, gp_L = max(0.0, pR), 0.0
            gv = gp_R
        else:
            gp_R, gp_L = 0.0, min(0.0, pL)
            gv = -gp_L
        # Boundary values use the curvature at the adjacent interior point.
        j = max(1, min(n - 2, i))
        fpp = ap[j] * (f[j + 1] - f[j]) - am[j] * (f[j] - f[j - 1])
        if i == 0 or i == n - 1:
            out[3, i] = -(f[i] - rhs[i] - 0.5 * dt * (fpp + y * (gv**2)))
            out[0, i] = 0.0
            out[1, i] = 1.0
            out[2, i] = 0.0
        else:
            out[3, i] = -(f[i] - rhs[i] - 0.5 * dt * fpp - 0.5 * dt * y * gv * gv)
            out[0, i] = -0.5 * dt * am[i] + dt * y * gp_L * inv_d[left]
            out[2, i] = -0.5 * dt * ap[i] - dt * y * gp_R * inv_d[right]
            out[1, i] = (1.0 + 0.5 * dt * (ap[i] + am[i])
                         + dt * y * (gp_R * inv_d[right] - gp_L * inv_d[left]))
        high = max(high, abs(out[3, i]))
    return high


def godunov(f_rhs, g, sdt, y):
    f = f_rhs.copy()
    system = np.empty((4, len(f)))
    tol = 1e-12 * (1.0 + np.max(np.abs(f_rhs)))
    for _ in range(12):
        if _system(system, f, f_rhs, g["inv_d"], g["ap"], g["am"], sdt, y) < tol:
            break
        *_, step, info = dgtsv(system[0, 1:], system[1], system[2, :-1], system[3],
                               overwrite_dl=1, overwrite_d=1, overwrite_du=1, overwrite_b=1)
        if info != 0:
            raise ArithmeticError(f"Godunov tridiagonal solve failed (info={info})")
        f += step
    return f
