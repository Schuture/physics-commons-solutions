"""MS-bar scalar partial-wave determinants on fixed three-dimensional saddles.

The singlet block by itself is exact at quadratic order for S=0. On a
two-field bubble it is only one factor in a block determinant (see solution).
The size and linear response tests here do not define an NLO prediction.
"""

from __future__ import annotations
import os

for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from scipy.integrate import simpson
from scipy.interpolate import CubicSpline
from scipy.special import zeta
from scipy.linalg import eigh_tridiagonal
from sphaleron_3d import solve_sphaleron_cheb, compute_singlet_det_gelfand_yaglom
from washout import cheb_on_grid


def free_derivatives(m, r, L):
    """Return r*u0'/u0 for all partial waves by downward recurrence.

    I_(nu+1)(z)/I_nu(z) = z/(2 nu+2 + z I_(nu+2)(z)/I_(nu+1)(z)).
    No Bessel-function underflow, even at small r.
    """
    z2 = (m * r) ** 2
    w = np.empty((L + 1, len(r)))
    t = 0.0
    for ell in range(L + 50 + int(m * r[-1]), -1, -1):
        t = z2 / (2 * ell + 3 + t)
        if ell <= L:
            w[ell] = (ell + 1) + t
    return w.T.copy()


def riccati_terms(r, U, m, L):
    """Born-subtracted partial waves including multiplicity (2*l+1)/2.

    With v = d log(u/u_free)/dr and b its linear response, advance b and
    v-b directly. Implicit trapezoidal steps damp the stiffness near r=0
    without subtracting two large logarithms. Only the root continuous
    at zero step is used. r is a uniform mesh starting with zero.
    """
    step = r[1]
    rw = free_derivatives(m, r, L)
    ell = np.arange(L + 1)
    # v' = U - 2*w*v - v^2; b' = U - 2*w*b; w = u_free'/u_free.
    # b(0)=v(0)=0, w*b -> (ell+1)*U(0)/(2*ell+3).
    b, d, integral = np.zeros((3, L + 1))
    hb = step * U[0] / (2 * ell + 3)
    hd = np.zeros_like(hb)
    for j in range(1, len(r)):
        sw = rw[j] / j
        denom = 1 + sw
        b = (b + 0.5 * (hb + step * U[j])) / denom
        # .5*step*d^2 + B*d + C = 0
        B = denom + step * b
        C = 0.5 * (step * b * b - hd) - d
        disc = B * B - 2 * step * C
        if np.min(disc) < 0:
            raise ValueError("singular Riccati solution or insufficient resolution")
        d = -2 * C / (B + np.sqrt(disc))
        integral += d
        hb = step * U[j] - 2 * sw * b
        hd = -2 * sw * d - step * (b + d) ** 2
    terms = (ell + 0.5) * step * (integral - 0.5 * d)
    if not np.all(np.isfinite(terms)):
        raise RuntimeError("determinant integration failed")
    return terms


def tail(terms, powers=3):
    """Fit the asymptotic inverse-even-power expansion and sum via Hurwitz zeta."""
    L = len(terms) - 1
    select = np.arange(int(0.65 * L), L + 1)
    nu = select + 0.5
    coeff = np.polynomial.polynomial.polyfit((L / nu) ** 2, terms[select] * nu**2, powers - 1)
    result = sum(c * L ** (2 * i) * zeta(2 + 2 * i, L + 1.5) for i, c in enumerate(coeff))
    return float(result), float(coeff[0])


def determinant(r, m2, m_inf_sq, L=128):
    """For O=-nabla^2+m^2(r), return D=+1/2 ln det(O/O_inf) in 3D DR."""
    if m_inf_sq <= 0 or r[0] != 0 or not np.allclose(np.diff(r), r[1]):
        raise ValueError("requires positive asymptotic mass and uniform radial mesh")
    m = np.sqrt(m_inf_sq)
    U = m2 - m_inf_sq
    dr = r[1]
    eig = float(
        eigh_tridiagonal(
            2 / dr**2 + m2[1:-1],
            -np.ones(len(r) - 3) / dr**2,
            eigvals_only=True,
            select="i",
            select_range=(0, 0),
        )[0]
    )
    if eig <= 0:
        raise ValueError("non-positive singlet block")
    born = -0.5 * m * simpson(r * r * U, x=r)
    terms = riccati_terms(r, U, m, L)
    tail3, c2 = tail(terms)
    tail2, _ = tail(terms, powers=2)
    c2_formula = -simpson(r**3 * U**2, x=r) / 8
    D = float(born + sum(terms) + tail3)
    return dict(
        D=D,
        kappa=float(np.exp(-D)),
        born=float(born),
        l0_sub=float(terms[0]),
        partial_sum=float(sum(terms)),
        tail=tail3,
        tail_two_terms=tail2,
        leading_fit=c2,
        leading_integral=float(c2_formula),
        R=r[-1],
        intervals=len(r) - 1,
        L=L,
        lowest_eigenvalue=eig,
        min_local_m2=float(min(m2)),
    )


def sphaleron_det(p, N=96, R=30.0, intervals=2400, L=128, *, legacy=False):
    res = solve_sphaleron_cheb(p, N=N, R_max=R, tol=1.0e-10)
    m0sq = p.y_S / res.v_phi**2
    A = 0.5 * p.x_HS
    minfsq = m0sq + A
    r = np.linspace(0.0, R, intervals + 1)
    h = cheb_on_grid(res, r)
    det = determinant(r, m0sq + A * h * h, minfsq, L)
    if legacy:
        ref = compute_singlet_det_gelfand_yaglom(
            res.xi, res.h, np.sqrt(minfsq), m0sq, A, l_max=L, R_max=R, n_pts=intervals + 1
        )
        det["original_GY_linear_h"] = ref["delta_S1_exact"]
        # Also pass the spectral profile sampled on the integration grid.
        r2 = np.linspace(1.0e-4, R, intervals + 1)
        ref2 = compute_singlet_det_gelfand_yaglom(
            r2,
            cheb_on_grid(res, r2),
            np.sqrt(minfsq),
            m0sq,
            A,
            l_max=L,
            R_max=R,
            n_pts=intervals + 1,
        )
        det["original_GY_spectral_h"] = ref2["delta_S1_exact"]
    return dict(N=N, m0sq=m0sq, minfsq=minfsq, A=A, **det)


def bubble_det(sol, intervals=2400, L=192):
    # Delta V_SS evaluated on the classical O(3) solution at fixed phi.
    # In z units the false-vacuum singlet mass squared is 2d.
    z = np.linspace(0.0, sol.z[-1], intervals + 1)
    u = CubicSpline(sol.z, sol.u)(z)
    w = CubicSpline(sol.z, sol.w)(z)
    m2 = -sol.d + 3 * sol.b * w * w + sol.a * u * u
    return determinant(z, m2, 2 * sol.d, L)
