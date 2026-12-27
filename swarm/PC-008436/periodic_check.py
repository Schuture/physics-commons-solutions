"""Check the CW calculation by imposing a periodic boundary condition in time.

For each k, the one-cycle RK4 map and each intermediate current are affine
functions of the initial Bloch vector. Evaluate them at 0 and the three unit
vectors, then solve (I - L)s0 = b. This removes the transient and makes
step-size refinement inexpensive. The driven equation and current operator
are those in hhg_solver.py. No mirror or time-reversal reduction is used.
"""
import numpy as np
from numba import njit

from hhg_solver import (
    _bloch_rhs_scalar, HaldaneParams, haldane_bz_grid, haldane_d_and_grad, harmonic_coeffs_cw,
)


@njit
def _cycle(d, gy, dt, r1, r2):
    """Return b, L and y currents for each of the four input vectors."""
    count, spc = gy.shape[:2]
    ends = np.empty((count, 4, 3))
    currents = np.empty((count, 4, spc))
    for i in range(count):
        for a in range(4):
            x = 1.0 if a == 1 else 0.0
            y = 1.0 if a == 2 else 0.0
            z = 1.0 if a == 3 else 0.0
            for j in range(spc):
                currents[i, a, j] = (gy[i, j, 0]*x + gy[i, j, 1]*y + gy[i, j, 2]*z)
                q = 2*j
                h = dt / 2
                k1 = _bloch_rhs_scalar(x, y, z, d[i,q,0], d[i,q,1], d[i,q,2], r1, r2)
                k2 = _bloch_rhs_scalar(x+h*k1[0], y+h*k1[1], z+h*k1[2],
                                       d[i,q+1,0], d[i,q+1,1], d[i,q+1,2], r1, r2)
                k3 = _bloch_rhs_scalar(x+h*k2[0], y+h*k2[1], z+h*k2[2],
                                       d[i,q+1,0], d[i,q+1,1], d[i,q+1,2], r1, r2)
                k4 = _bloch_rhs_scalar(x+dt*k3[0], y+dt*k3[1], z+dt*k3[2],
                                       d[i,q+2,0], d[i,q+2,1], d[i,q+2,2], r1, r2)
                x += (dt/6)*(k1[0] + 2*k2[0] + 2*k3[0] + k4[0])
                y += (dt/6)*(k1[1] + 2*k2[1] + 2*k3[1] + k4[1])
                z += (dt/6)*(k1[2] + 2*k2[2] + 2*k3[2] + k4[2])
            ends[i, a, 0], ends[i, a, 1], ends[i, a, 2] = x, y, z
    b = ends[:, 0, :]
    L = (ends[:, 1:, :] - ends[:, :1, :]).transpose(0, 2, 1)
    return b, L, currents


def periodic_fields(t, a0, endpoints, drive, omega, T1, T2, nk, spc, max_n):
    """Calculate the parallel y response for all isotropic gamma=0 endpoints.

    Share k and time nodes. In d_z = lambda_v + t2*S, S and its gradient
    are the same for all three endpoints and both spins. The trial Hamiltonian
    below just evaluates these functions at lambda_v=0, t2=1. We set the
    physical parameters before propagating and sum both spin currents.
    """
    kx, ky = (a.ravel() for a in haldane_bz_grid(nk, a0)[:2])
    dt = 2*np.pi / (omega*spc)
    nodes = np.arange(2*spc+1) * (dt/2)  # include the midpoints and period endpoint
    ax, ay = drive(nodes)
    trial = HaldaneParams(t, t, 0., 0., 1., np.pi/2, a0)
    currents = {k: np.zeros(spc) for k in endpoints}
    batch = max(1, 32768 // spc)
    for i in range(0, nk*nk, batch):
        sl = slice(i, i+batch)
        d, _, gy = haldane_d_and_grad(kx[sl, None]+ax, ky[sl, None]+ay, trial)
        gy = gy[:, :-1:2, :]
        S = d[:, :, 2].copy()
        Sy = gy[:, :, 2].copy()
        for name, (lv, so) in endpoints.items():
            for t2 in (so, -so):
                d[:, :, 2] = lv + t2*S
                gy[:, :, 2] = t2*Sy
                b, L, J = _cycle(d, gy, dt, 1/T1, 1/T2)
                # Explicit final singleton axis works on both NumPy 1.x and 2.x.
                s = np.linalg.solve(np.eye(3) - L, b[..., None])[..., 0]
                # J(s) = J(0) + sum_i s_i (J(e_i) - J(0)), evaluated at s=s(0).
                currents[name] += np.sum(J[:, 0], axis=0) + np.einsum(
                    "ia,iaj->j", s, J[:, 1:] - J[:, :1]
                )
    return {
        name: harmonic_coeffs_cw(nodes[:-1:2], jy/(nk*nk), omega, max_n=max_n)[2]
        for name, jy in currents.items()
    }
