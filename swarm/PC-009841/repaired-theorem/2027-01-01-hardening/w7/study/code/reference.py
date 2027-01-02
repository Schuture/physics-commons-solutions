"""All masks, unrestricted click marginal and exact series through N pairs.

This module is never called by a sampler. The spectral residual check refers
to the ideal orthonormal polar factor of the supplied floating point frame.
See the numerical appendix for the roundoff budget and assumptions.
"""
from collections import defaultdict
from math import sqrt
import numpy as np

from common import LD, group, mobius, numbers, pair
from native import containment


def frob(x):
    return np.sqrt(np.sum(x.real*x.real + x.imag*x.imag, axis=(-2, -1)))


def reference_frame(R):
    """Estimate a uniform spectral error for all input compressions."""
    m, k = R.shape
    e = np.asarray(R, np.clongdouble)
    assert frob(e.conj().T @ e - np.eye(k)) < 1.e-8
    C = e @ e.T
    D = C.astype(complex)
    u = np.finfo(LD).eps/2
    budget = 128*(m+1)**2*u
    defect = frob(e.conj().T @ e - np.eye(k)) + budget
    dist = 3*defect + frob(C-D) + budget
    return D, dist


def singular_budgets(U, s, Vh, D, frame_error):
    """Bound the singular value errors from orthogonality and factorization."""
    h = U.shape[-1]
    eps = np.finfo(LD).eps/2
    I = np.eye(h)
    X, Y = U.astype(np.clongdouble), Vh.astype(np.clongdouble)
    e1 = frob(X.conj().transpose(0, 2, 1) @ X - I)
    e2 = frob(Y @ Y.conj().transpose(0, 2, 1) - I)
    e3 = frob((X*s[:, None, :]) @ Y - D)
    assert max(e1.max(), e2.max(), e3.max()) < 1.e-8 and s.max() < 1.01
    return frame_error + 2*(e1+e2) + e3 + 1024*(h+1)**2*eps


def exact(R, nu, N, validate=True, batch=2048):
    """Returns (joint[mask, N], click[mask], numerical diagnostics).

    validate=False skips the SVD residuals, e.g. for fast exploratory use.
    The full click marginal uses the determinant itself, not a truncated sum.
    """
    R = np.asarray(R, complex)
    m, k = R.shape
    assert 0 < k <= m <= 20 and 0 < nu <= 16 and 0 <= N <= 1024
    D, frame_error = reference_frame(R)
    u = LD(nu)/(1+LD(nu))
    data = np.empty((1 << m, N+2), LD)
    data[0] = containment(np.empty((1, 0)), k, nu, N)[0]
    growth = data[0, -1]*(1 << m)
    eta = LD(0)
    largest = LD(0)
    for h, (masks, rows) in enumerate(group(m)):
        if not h:
            continue
        q = 1 << (m-h)
        for start in range(0, len(rows), batch):
            ix = rows[start:start+batch]
            A = D[ix[:, :, None], ix[:, None, :]]
            if validate:
                U, s, Vh = np.linalg.svd(A)
                radius = singular_budgets(U, s, Vh, A, frame_error)
                largest = max(largest, np.max(radius))
            else:
                s = np.linalg.svdvals(A)
            values = containment(s, k, nu, N)
            data[masks[start:start+batch]] = values
            W = values[:, -1]
            growth += W.sum()*q
            if validate:
                top = s[:, 0].astype(LD)
                zeta = u*(2*top+radius)*radius/(1-u*top**2)
                assert np.all((zeta >= 0) & (h*zeta < .001))
                eta += q*(W*h*zeta).sum()
    mobius(data)
    raw_negative = -np.minimum(data, 0).sum()
    infeasible = LD(0)
    for h, (masks, _) in enumerate(group(m)):
        # Last column is unrestricted even when h exceeds the photon cap.
        end = min(N+1, (h+1)//2)
        block = data[masks, :end]
        infeasible += np.abs(block).sum()
        data[masks, :end] = 0
    data[0, 1:-1] = 0
    np.maximum(data, 0, out=data)
    P, clicks = data[:, :-1], data[:, -1]
    b = numbers(k, nu, N)
    total_error = abs(P.sum(axis=0)-b).sum()
    mass_error = abs(clicks.sum()-1)
    assert max(total_error, mass_error, raw_negative) < 1.e-6
    # One conservative budget for either resulting array, also covering
    # conversion to binary64. Accounts for amplification by subset inversion.
    bound = 2*eta + 128*(m+N+2)**2 * np.finfo(LD).eps/2*growth + LD("1e-13")
    assert not validate or max(total_error, mass_error) < bound
    stats = dict(negative=float(raw_negative), impossible=float(infeasible),
                 total_error=float(total_error), mass_error=float(mass_error),
                 tail=float(1-b.sum()), growth=float(growth),
                 singular_bound=float(largest) if validate else None,
                 ref_l1=float(bound) if validate else None)
    return np.array(P, dtype=float, order="C"), clicks.astype(float), stats


def independent(R, nu):
    """Independent bits with correct one-site vacuum probabilities."""
    n = nu*np.sum(abs(R)**2, axis=1)
    vacuum = ((1+n)**2 - nu*(1+nu)*abs(np.diag(pair(R)))**2)**(-.5)
    p = np.ones(1)
    for v in vacuum:
        p = np.concatenate([v*p, (1-v)*p])
    return p


def fock(R, nu, N):
    """Independent recursion in an orthonormal occupation basis, tiny m only."""
    m, k = R.shape
    basis = np.eye(m, dtype=int)
    state = {tuple([0]*m): (1+nu)**(-k/4)}
    P = np.zeros((1 << m, N+1))
    for l in range(N+1):
        for occ, amplitude in state.items():
            mask = sum((1 << i) for i, photons in enumerate(occ) if photons)
            P[mask, l] += abs(amplitude)**2
        if l == N:
            break
        result = defaultdict(complex)
        for mode in R.T:
            # Apply the transformed creation operator twice per squeezer.
            branch = state
            for _ in range(2):
                vec = defaultdict(complex)
                for occ, amplitude in branch.items():
                    for i in range(m):
                        vec[tuple(occ+basis[i])] += amplitude*mode[i]*sqrt(1+occ[i])
                branch = vec
            scale = sqrt(nu/(1+nu))/(2*(l+1))
            for occ, amplitude in branch.items():
                result[occ] += scale*amplitude
        state = result
    return P


def exact_mpf(R, nu, N, digits=75):
    """Independent high-precision determinants and traces without an SVD."""
    import mpmath as mp
    m, k = R.shape
    result = np.zeros((1 << m, N+2))
    with mp.workdps(digits):
        nu = mp.mpf(float(nu))
        b = (1+nu)**(-mp.mpf(k)/2)
        D = mp.matrix(R.tolist())
        D = D * D.T
        cols = [[b]+[mp.mpf(0)]*N+[b]]
        for mask in range(1, 1 << m):
            ix = [i for i in range(m) if mask >> i & 1]
            A = mp.matrix([[D[i, j] for j in ix] for i in ix])
            A = (A.H @ A) * (nu/(1+nu))
            X = mp.eye(len(ix))
            p = [0]
            c = [b]
            for j in range(1, N+1):
                X = X @ A
                p.append(mp.re(sum(X[i, i] for i in range(len(ix)))))
                c.append(sum(p[t]*c[j-t] for t in range(1, j+1))/(2*j))
            c.append(b/mp.sqrt(mp.re(mp.det(mp.eye(len(ix))-A))))
            cols.append(c)
        for mask in range(1 << m):
            t = mask
            while True:
                sign = (-1)**((mask ^ t).bit_count())
                for j in range(N+2):
                    # Sum into a scratch row at full accuracy.
                    if t == mask and not j:
                        row = [mp.mpf(0)]*(N+2)
                    row[j] += sign*cols[t][j]
                if t == 0:
                    break
                t = (t-1) & mask
            result[mask] = [float(x) for x in row]
    return result[:, :-1], result[:, -1]

