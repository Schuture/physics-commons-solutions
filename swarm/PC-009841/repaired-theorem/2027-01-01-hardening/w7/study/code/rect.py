"""A deterministic implementation of the finite W9 projection.

It retains all matched count terms and uses subset inversion on the clicks.
The subset expansion is deliberately different from W11's polynomial
site-correction algorithm. No click probabilities or fit scores are inputs.

Writing A(Z) for the real matrix of z -> Z conjugate(z), C(P) for the
ordinary realification, set Z=A(D_res), M=A(D_mat), C=C(P_E). For each
T subset of the clicks, quadrature-compress the second determinant to T:

  det(I-z Z)^(-1/2)
  det(I-w C_T-t M_T-t x^2 [Z (I-z Z)^(-1)]_T)^(-1/2).

The z^l w^l t^(n-l) x^(2a) coefficients are overlaps of l-fold reduced
operators. Inverting a triangular system gives the harmonic sums for
i+j <= 0, 2, 4. The numerical appendix gives a derivation.
"""
import ctypes as ct
import numpy as np
from native import ptr, integer, address, base


def operator(A, anti=False):
    """Matrix from real and imaginary quadratures, with optional conjugation."""
    B = np.concatenate([A.real, A.imag], axis=0)
    D = np.concatenate([-A.imag, A.real], axis=0)
    return np.concatenate([B, -D if anti else D], axis=1)


def frames(R, ix, active, inactive=None, with_axes=False):
    """Use the fitted input directions to split the active pair matrix.

    active is a complex k-vector giving the data on the active inputs.
    inactive is the image of the remaining inactive component, or None.
    """
    m, k = R.shape
    if k <= 2:
        matched = R
        unused = np.zeros_like(R)
    else:
        # Orthogonalize over R, retaining both real and imaginary axes.
        X = np.column_stack([active.real, active.imag])
        W, s, _ = np.linalg.svd(X, full_matrices=False)
        if s[-1] < 1.e-10*max(1., s[0]):
            # A real first axis can be completed deterministically.
            eye = np.eye(k)
            X[:, 1] = eye[:, np.argmin(abs(W[:, 0]))]
            X[:, 0] = W[:, 0]
            W = np.linalg.qr(X)[0]
        matched = R @ W
        unused = R-matched @ W.T
    axes = matched
    if inactive is not None and k < m and np.linalg.norm(inactive) > 1.e-10:
        axes = np.column_stack([matched, inactive])
    axes = np.linalg.qr(axes)[0]
    projected = np.eye(m, dtype=complex)[:, ix] - axes @ axes[ix].conj().T
    U, s, _ = np.linalg.svd(projected, full_matrices=False)
    E = U[:, s > 1.e-8]
    C = E[ix] @ E[ix].conj().T
    residual = E.conj().T @ unused
    M = matched[ix] @ matched[ix].T
    if with_axes:
        # QR may rotate the active axes by phases. Keep their original
        # phases for the pair matrix and take only the inactive QR column.
        basis = np.column_stack([matched, axes[:, matched.shape[1]:]])
        return (C, M, E, residual), basis[ix], matched.shape[1]
    return C, M, E, residual


lib = ct.CDLL(str(base / "librect.so"))
lib.rectangle.argtypes = [integer]*6+[ptr]*5
lib.rectangle.restype = integer


def harmonics(ix, parts, N, degree, extended=False):
    """Return cumulative harmonic sums at every even degree through degree.

    Columns count pairs; the physical normalization and squeezing power
    must still be applied. Matrix products and diagonalization use doubles.
    """
    C, M, E, residual = parts
    h, B = len(ix), E.shape[1]
    assert degree in (0, 2, 4)
    assert 0 < h <= 30 and 0 <= N <= 128
    if h > 2*N:
        return np.zeros((degree//2+1, N+1))
    H = operator(residual @ residual.T, anti=True)
    # +/- eigenvalues are imposed exactly by symmetrizing each pair.
    values, modes = np.linalg.eigh(H)
    values = (values-values[::-1])*.5
    kept = np.abs(values) > 1.e-12
    eig = np.ascontiguousarray(values[kept], float)
    V = np.ascontiguousarray(operator(E[ix]) @ modes[:, kept], float)
    A, Z = (np.ascontiguousarray(x, float) for x in (operator(C), operator(M, True)))
    out = np.empty((degree//2+1, 2*N+1))
    rc = lib.rectangle(h, B, 2*N, degree//2, len(eig), int(extended),
                       *map(address, [eig, A, Z, V, out]))
    if rc:
        raise MemoryError("C++ subset contraction failed")
    if not np.isfinite(out).all():
        raise ArithmeticError("nonfinite harmonic contraction")
    return out[:, ::2].copy()

