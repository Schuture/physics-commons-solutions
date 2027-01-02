"""Small W2 amplitude gates before detection and harmonic truncation."""
from math import sqrt
import numpy as np
from scipy.special import expit

from dense import compositions, powers, creation, projection


def regular(active, inactive, parts, diag):
    """Finite mask tests used for applying the two smooth gates."""
    return (diag.get("fitted", False) and np.linalg.norm(inactive) > 1.e-8
            and np.linalg.svd(np.c_[active.real, active.imag],
                              compute_uv=False)[-1] > 1.e-8 and parts[2].shape[1] > 0)


def taper(x):
    """C-infinity gate. One through radius 1/2, zero at radius 1."""
    if x <= .5:
        return 1.
    if x >= 1.:
        return 0.
    return expit(1/(x-.5)-1/(1-x))


def apply_columns(V, occ, v, n):
    """Apply a transformed normalized creation monomial at total n."""
    for i, p in enumerate(occ):
        for j in range(1, p+1):
            A = np.tensordot(V[:, i], creation(n, len(V)), axes=1)
            v = A @ v/sqrt(j)
            n += 1
    return v


def gated(ix, R, a, b, param, parts, n, eps3=.25, epsL=.375, degree=4):
    """Unscaled weights at one total. Only for stable nonzero fits."""
    m, h = len(R), len(ix)
    _, M, E, residual = parts
    Y, field = param.lam*(R @ a.conj()), R @ a+b
    count = np.vdot(field, Y).real
    # The third column after rotation is the e3 direction. Any phase works.
    O = np.linalg.qr(np.column_stack([a.real, a.imag]))[0]
    B = np.column_stack([R @ O, b/np.linalg.norm(b)])
    J = B.conj().T @ np.column_stack([field, Y])
    assert np.linalg.matrix_rank(J, tol=1.e-9) == 2
    W = np.linalg.qr(J, mode="complete")[0]
    V = B[ix] @ W
    G = W.conj().T @ np.diag([1., 1., 0.]) @ W.conj()
    assert np.linalg.norm(V @ G @ V.T-M) < 1.e-8
    matched = powers(G, n)
    residual_kets = powers(residual @ residual.T, n)
    keep = [min(x) > 0 for x in compositions(n, h)]
    ops = []
    for r in range(0, n+1, 2):
        L = n-r
        c = taper(abs(L-count)/(m*epsL))
        Psi = np.zeros((len(compositions(L, h)), 3), complex)
        for occ, val in zip(compositions(L, 3), matched[L//2]):
            ket = apply_columns(V, occ, np.ones(1), 0)
            gates = np.array([1., c, c*taper(occ[2]/(m*eps3))])
            Psi += val*ket[:, None]*gates
        columns = [apply_columns(E[ix], occ, Psi, L)[keep]
                   for occ in compositions(r, E.shape[1])]
        ops.append(np.stack(columns, axis=2))
    vals = np.zeros(3)
    for i, U in enumerate(ops):
        for j, T in enumerate(ops):
            for g in range(3):
                X = U[:, g].conj().T @ T[:, g]
                Z = projection(X, E.shape[1], 2*i, 2*j, degree)
                vals[g] += np.vdot(residual_kets[i], Z @ residual_kets[j]).real
    return vals
