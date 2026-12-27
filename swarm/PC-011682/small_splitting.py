"""Numerically stable form of the original two-singlet EW reconstruction.

No extra terms in the seesaw expansion.  The trace of M_R M_R^dagger would
hide most of the significant digits of its eigenvalue gap.  Form just its
traceless part before diagonalization, retaining the physical splitting even
when Mbar +/- Delta M/2 round to the same floating-point number.
"""

import numpy as np
import hnl_rates as hr
import bau_propagation as bp


def symmetric_inputs(order, M, mu, x, y, eta, delta=None):
    theta, m, _ = hr.casas_ibarra_theta(order, M, mu, x, y, eta, delta=delta)
    m1, m2 = m[1:] if order == "NH" else m[:2]
    s, d = m1 + m2, m1 - m2
    h = np.sqrt(1.0 - (mu / 2) ** 2)
    # M_R = a I + b sigma_z + (c+i*f) sigma_x
    a = M - 0.5 * s * np.cosh(2 * y)
    b = -0.5 * (M * mu + d * np.cos(2 * x))
    c = -0.5 * d * np.sin(2 * x) / h
    f = -0.25 * mu * s * np.sinh(2 * y) / h
    mr = np.array([[a + b, c + 1j * f], [c + 1j * f, a - b]])
    traceless = 2 * np.array([[a * b, a * c - 1j * b * f], [a * c + 1j * b * f, -a * b]])
    ev, u = np.linalg.eigh(traceless)
    masses = np.sqrt((a * a + b * b + c * c + f * f) + ev)
    gap2 = float(ev[1] - ev[0])
    if not gap2 > 0.0:
        raise ValueError("The precisely degenerate symmetric-phase case is outside this scan")
    # Fix the Takagi column phases so that V^dagger M_R V* is real positive.
    phases = np.angle(np.diag(u.conj().T @ mr @ u.conj()))
    v = u * np.exp(0.5j * phases)
    MN = np.array([M * (1.0 - mu / 2), M * (1.0 + mu / 2)])
    yukawa = (np.sqrt(2.0) / hr.V_EW) * ((theta * MN) @ v.conj())
    return masses, yukawa, gap2, v


def yield_b(order, M, mu, x, U2, eta, delta=None, **solver_options):
    y = hr.im_w_from_U2(order, M, U2, mu=mu, re_w=x)
    if y <= 0:
        raise ValueError("Nonpositive Im omega")
    masses, yukawa, gap2, _ = symmetric_inputs(order, M, mu, x, y, eta, delta)
    return bp.solve_qke_fast(yukawa, *masses, mass_squared_difference=gap2, **solver_options)
