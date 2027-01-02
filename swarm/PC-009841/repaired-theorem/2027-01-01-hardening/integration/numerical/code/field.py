"""Full-read F5 pilot and finite F14 response fit, in double precision.

All selections are functions of the supplied frame and mask. No physical
probability, occupation sample or reference-table row enters this module.
"""
from dataclasses import dataclass
from functools import lru_cache
import math
import numpy as np
from scipy.optimize import brentq

from rect import operator


def pack(z):
    return np.r_[z.real, z.imag]


def unpack(x):
    return x[:len(x)//2] + 1j*x[len(x)//2:]


@dataclass(frozen=True)
class Pilot:
    alpha: float
    nu: float
    lam: float
    d: float
    rho: float
    qL: float
    z: float
    q: float
    a: float
    depth: int
    updates: tuple


@lru_cache(None)
def parameters(alpha, nu, depth=3):
    """Scalar input curve, two crossings and finite sequence (F1,F5,F8)."""
    rho = alpha*nu
    d, lam = 1/(1+rho), math.sqrt(nu/(1+nu))
    if not (0 < alpha and alpha*(3+rho) < 2):
        raise ValueError("choose a strictly informative pilot point")

    def Q(z):
        if z == 1:
            return 1-d
        c = 1-z
        # x=c u in eq:xz. Divide out a factor c to stay away from the
        # vanishing derivative in the raw equation near the endpoint.
        u = brentq(lambda u: (alpha+c*u)*c*((1+u)/(1+c*u))**2-u*(1+1/nu),
                   0., rho+1., xtol=1.e-14)
        return 1-d*(1+u)

    def J(q):
        t = q/(1-q)
        r = (1+t)*d
        # A geometric tail, used only for the well-separated demonstration points.
        if not 0 < r < 1:
            raise ArithmeticError("threshold series at an endpoint")
        jmax = math.ceil(math.log(1.e-15*(1-r)/max(1., t))/math.log(r))
        if jmax > 200_000:
            raise ArithmeticError("series cap exceeded")
        j = np.arange(1, jmax+1)
        return float((t*r**j/(1+t*j)**2).sum())

    def crossing(f):
        z = brentq(lambda z: f(Q(z))-z, 1.e-6, .90, xtol=1.e-13)
        return z, Q(z)

    z, q = crossing(J)
    _, qL = crossing(lambda q0: q0/(rho+q0))
    a = 1-d/(1-q)
    values = d/np.array([1-lam, 1+lam, 1.])
    updates = []
    q0 = qL
    for _ in range(depth):
        z0 = J(q0)
        tau = (1-z0)*(1-q0)
        y = brentq(lambda t: (1-t)*(1-Q(t)) - t*tau/z0, 0., 1.)
        q1 = Q(y)
        tau1 = (1-y)*(1-q1)
        gain = y/(z0*(1-y))*(values/(y*values+tau1)-1)
        updates.append((q0, z0, gain))
        q0 = q1
    return Pilot(alpha, nu, lam, d, rho, qL, z, q, a, depth, tuple(updates))


def pilot(R, D, ix, param):
    """Use f=1 so the spectral problem can be restricted to clicks."""
    m = len(D)
    A = operator(D[np.ix_(ix, ix)], True)
    s, lines = np.linalg.eigh(A)
    top = unpack(lines[:, -1])
    gap = s[-1]-s[-2]
    if gap < 1.e-11 or s[-1] < 1.e-12:
        # Deterministic data-only fallback for a tie or a zero matrix.
        return top, top, max(0., s[-1]), gap, A
    w = D[:, ix] @ top.conj()
    d, rho, qL = param.d, param.rho, param.qL
    v = np.full(m, d)
    v[ix] += (1-qL-d)*(1+rho)/(rho+qL)
    w /= v
    w *= np.sqrt(m*qL)/np.linalg.norm(w)
    for q, z, gain in param.updates:
        B = -(1-z)*w
        B[ix] += w[ix]/(1-d/(1-q)*np.exp(-abs(w[ix])**2/(1-q)))
        y = R.conj().T @ B
        w = gain[2]*B + R @ ((gain[0]-gain[2])*y.real+1j*(gain[1]-gain[2])*y.imag)
    return w[ix]/np.sqrt(d), top, s[-1], gap, A


def equations(x, K, v, jacobian=False):
    """Eliminate the dark coordinates exactly, since their M vanishes."""
    t = 1-v
    y = x.reshape(2, -1)
    T = t*np.sum(y*y, axis=0)
    R = t*np.exp(-T)
    g = 1/(1-R)
    M = (y*g).ravel()
    f = K @ M - v*M - t*x
    if not jacobian:
        return f, M, T, R
    B = 2*t*R*g*g
    # Real amplitude derivative, two-by-two blocks at each site.
    H = K-v*np.eye(len(x))
    a, b = np.split(H, 2, axis=1)
    c = -B*y[0]*y[1]
    J = np.column_stack([a*(g-B*y[0]**2)+b*c, b*(g-B*y[1]**2)+a*c])
    J.flat[::len(x)+1] -= t
    return J


def newton(start, K, v, limit=16):
    """Backtracking Newton with a nonzero-root test."""
    x = start.copy()
    lower = 1.e-4*np.linalg.norm(x)
    for j in range(limit+1):
        f, M, T, R = equations(x, K, v)
        f2 = f @ f
        norm = np.linalg.norm(x)
        if not lower < norm < 1.e4 or not np.isfinite(f2):
            return None
        if f2 <= (1.e-10*norm)**2:
            return x, M, T, R, j, math.sqrt(f2)/norm
        if j == limit:
            break
        try:
            dx = np.linalg.solve(equations(x, K, v, True), f)
        except np.linalg.LinAlgError:
            return None
        for j0 in range(7):
            proposal = x - dx*(.5**j0)
            g = equations(proposal, K, v)[0]
            if g @ g < f2:
                x = proposal
                break
        else:
            return None
    return None


def tilt_mesh(m, nominal):
    """Symmetric grid with spacing at most m^-2. Visit the center first."""
    radius = min(.06, nominal/2)
    count = math.ceil(radius*m*m)
    return [nominal]+[nominal+sign*radius*j/count
                      for j in range(1, count+1) for sign in (-1, 1)]


def fit(R, D, ix, param, mesh=False):
    """Fit a direction, returning its active list and inactive image.

    The additional spectral tilt choices allow nonzero roots on small
    records. Minimize the F14 mismatch over the converged alternatives.
    """
    m, k = R.shape
    seed, top, line, gap, A = pilot(R, D, ix, param)
    K = param.lam*A
    c = min(.999999, param.lam*line)
    critical = 1-math.sqrt(1-c)
    candidates = (tilt_mesh(m, param.a) if mesh else
                  (param.a, .8*param.a, 1.2*param.a, .8*critical))
    best = None
    if gap > 1.e-11:
        for v in candidates:
            if not 1.e-8 < v < critical:
                continue
            t = 1-v
            amp2 = math.log(t*t/(1-c))/t
            for retry, vec in enumerate((seed, top)):
                size = np.linalg.norm(vec)
                if size < 1.e-12:
                    continue
                direction = vec/size
                start = pack(direction)*math.sqrt(amp2/np.sum(abs(direction)**4))
                sol = newton(start, K, v)
                if sol is None:
                    continue
                x, M, T, G, nit, residual = sol
                xbar = float((v/t)*np.sum(1/(1-G)-T*G/(1-G)**2)/m)
                logratio = math.log(param.lam*math.sqrt(xbar*(xbar+k/m))/(1+xbar))
                mismatch = abs(math.log(v)-logratio)
                if best is None or mismatch < best[0]:
                    best = (mismatch, unpack(M), v, nit, residual, retry, xbar)
                break
    if best is None:
        # Keep the exact pair split on failure. Only its direction changes.
        M = seed if np.linalg.norm(seed) > 1.e-12 else top
        diag = dict(fitted=0, gap=gap)
    else:
        err, M, v, nit, res, retry, xbar = best
        diag = dict(fitted=1, mismatch=err, v=v, nit=nit, residual=res,
                    retry=retry, gap=gap, xbar=xbar, at_nominal=int(v==param.a))
    active = R[ix].conj().T @ M
    inactive = -(R @ active)
    inactive[ix] += M
    return active, inactive, diag

