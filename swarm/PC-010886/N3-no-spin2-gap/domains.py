"""Exact domain checks. Input dimensions are integers in units of 1/UNIT."""

from radial import moments, indices, zeros, require, lifted
from weights import shift, affine, compact, ROOT_DEN, ROOT
import numpy as np
from accelerate import gmp, Projection

UNIT = 10**8


def pows(k, n):
    return np.array([k**i for i in range(n)], dtype=object)


def prep(N, H, l, mixed, isolated=False, threshold=None, compile_table=False, table=None):
    """Return moment arrays, with extra sqrt(2) on odd powers of E.
    Use z=D-a as the last variable; a=0 for isolated cases.
    """
    a = 0 if isolated else (threshold if threshold is not None else (l + 1 if l else 3))
    K = H - a - 1
    require(K >= 0 and H >= 5)
    if compile_table and gmp is not None:
        S, den = lifted(l, K, mixed, table)
        mat = Projection.build(S, den, N, a, mixed)
        if mixed and not isolated:
            mat.compress(N, 2 * ROOT_DEN, 2 * ROOT + 1)
        elif mixed and isolated and N >= 13:
            mat.compress(N, 2 * ROOT_DEN, 2 * ROOT + 1, bits=224)
        elif not mixed and not isolated:
            mat.compress(N, 2 * ROOT_DEN, 2 * ROOT + 1, sides=1)
        return mat, den
    U, den = moments(l, K, N, mixed)
    ids = [i for i, (u, b) in enumerate(indices(N)) if u % 2]
    U[0, :, ids], U[1, :, ids] = 2 * U[1, :, ids], U[0, :, ids].copy()
    return shift(U, a), den


def dot(U, W):
    # U axes Z2, monomial, x, D. W axes monomial, external power.
    ss = U.shape
    return (W.T @ U.transpose(1, 0, 2, 3).reshape(ss[1], -1)).T.reshape(ss[0], ss[2], ss[3], -1)


def project(tab, F, mixed):
    U, den = tab
    if isinstance(U, Projection):
        return U(F, mixed)
    if mixed:
        A, B, Q, R, C = F
        return dot(U[:, 0], C + Q) + dot(U[:, 1], C - Q)
    if len(F) == 1:
        return dot(U[:, 0], F[0])[:, 0]
    A, B, Q, R, C = F
    return np.stack([dot(U[:, 0], v)[:, 0] for v in (A, B, R)], axis=1)


def tail(N, H, F):
    """u=H/E, v=J/E^2. Multiply response by u^N.
    output [sqrt part, channel, u, v, leg].
    """
    if len(F) == 1:
        Z = [F[0]]
    else:
        A, B, Q, R, C = F
        Z = [A, B, R, C + Q, C - Q]
    A = zeros(2, len(Z), N + 1, N // 2 + 1, N + 1)
    for i, (a, b) in enumerate(indices(N)):
        for j, z in enumerate(Z):
            A[a % 2, j, N - a - 2 * b, b, :] = z[i] * H ** (a + 2 * b)
    return A


def leg_axes(box):
    s0, s1, e0, e1 = box
    S = (2 * (s0 + s1), 2 * (s1 - s0), 0)
    E = (2 * (e0 + e1), 0, 2 * (e1 - e0))
    P = (s0 + s1 + e0 + e1, s1 - s0, e1 - e0)
    D = (2 * (e0 + e1 - s0 - s1), -2 * (s1 - s0), 2 * (e1 - e0))
    return S, E, P, D


def midrad(X):
    # twice ROOT_DEN times an enclosure, using one unit of width for sqrt(2)
    return X[0] * (2 * ROOT_DEN) + X[1] * (2 * ROOT + 1), abs(X[1])


corners = ((-1, -1), (-1, 1), (1, -1), (1, 1))


def leg_bounds(X, axis, both=False):
    """Affine lower, and optionally upper, bounds rendered at external corners.
    All arrays use common factor (4*UNIT)^N * (2 ROOT_DEN).
    """
    a, b, c = axis
    Y = affine(X, a, 1, 4 * UNIT)
    M, R = midrad(Y)
    w = abs(b) + abs(c)
    err = R[..., 0] + w * R[..., 1] + (abs(M[..., 2:]) + R[..., 2:]) @ pows(w, M.shape[-1])[2:]
    V = np.stack([M[..., 0] + (i * b + j * c) * M[..., 1] for i, j in corners])
    return (V - err, V + err) if both else (V - err,)


def even_bounds(T, box, single=False):
    S, E, P, D = leg_axes(box)
    if single:
        return leg_bounds(T, S)[0][:, None]
    return np.stack(
        leg_bounds(T[:, 0], S) + leg_bounds(T[:, 1], E) + leg_bounds(T[:, 2], P, True), axis=1
    )


def odd_bounds(T, box):
    """Affine bounds when both x=(e-s)^2 and p=(e+s)/2 vary."""
    S, E, (p, b, c), (d, f, g) = leg_axes(box)
    v = 4 * UNIT
    A = affine(T, p, 1, v)
    A = affine(A.swapaxes(1, -1), d * d, 1, v * v).swapaxes(1, -1)
    M, R = midrad(A)
    wd = abs(f) + abs(g)
    wx = wd * (2 * abs(d) + wd)
    wp = b + c
    r, s = M.shape[0], M.shape[-1]
    err = abs(M) + R
    err[0, :, 0] = R[0, :, 0]
    err[0, :, 1] = R[0, :, 1]
    ext = 0
    if r > 1:
        err[1, :, 0] = R[1, :, 0]
        ext = abs(M[1, :, 0]) * (wd**2)
    loss = pows(wx, r) @ (err @ pows(wp, s)) + ext
    F = M[0, :, 0] - loss
    L = M[0, :, 1]
    G = M[1, :, 0] * (2 * d) if r > 1 else 0
    return np.stack([F + (i * b + j * c) * L + (i * f + j * g) * G for i, j in corners])[:, None]


def psd(Z):
    """Shape [corner, 1 or 4, ...], with off-diagonal bounds on TWICE the entry."""
    if Z.shape[1] == 1:
        return (Z >= 0).all()
    a, b, p, q = Z[:, 0], Z[:, 1], Z[:, 2], Z[:, 3]
    if not (a >= 0).all() or not (b >= 0).all():
        return False
    return (4 * a * b >= np.maximum(abs(p), abs(q)) ** 2).all()


def halves(Z):
    d = Z.shape[-1]
    L = pows(2, d)
    return compact(Z) * L[::-1], shift(Z, 1) * L


def shorten_line(Z, bits=144):
    """Reduce the sizes entering bisection. Division is by a single
    power of two for the entire input, with outward rounding.
    """
    shift = min((int(v).bit_length() for v in Z.flat if v), default=0) - bits
    if shift <= 0:
        return None
    Y = Z >> shift
    if Z.shape[1] == 4:
        Y[:, 2] = np.minimum(Y[:, 2], Y[:, 3])
        Y[:, 3] = -((-np.maximum(Z[:, 2], Z[:, 3])) >> shift)
    return Y


def check_line(Z, dep=24, stat=None):
    if gmp is not None and stat is None and Z.ndim == 3:
        Y = shorten_line(Z)
        if Y is not None:
            small = np.ascontiguousarray(Y.reshape(-1, Y.shape[-1]), dtype=object)
            if gmp.check_line(small, Y.shape[1], dep):
                return True
        data = np.ascontiguousarray(Z.reshape(-1, Z.shape[-1]), dtype=object)
        return gmp.check_line(data, Z.shape[1], dep)
    if stat is not None:
        stat[0] += 1
    if psd(Z):
        return True
    if dep == 0 or not psd(Z[..., [0, -1]]):
        return False
    L, R = halves(Z)
    return check_line(L, dep - 1, stat) and check_line(R, dep - 1, stat)


def check_tail(Z, dep=18, stat=None):
    # Z in two homogeneous variables; alternate split directions
    if stat is not None:
        stat[0] += 1
    if psd(Z):
        return True
    if dep == 0 or not psd(Z[..., [0, -1], :][..., [0, -1]]):
        return False
    L, R = halves(Z)
    return check_tail(L.swapaxes(-2, -1), dep - 1, stat) and check_tail(
        R.swapaxes(-2, -1), dep - 1, stat
    )


def tails_ok(T, box, single=False, stat=None):
    # Move to homogeneous chart before estimating external variations.
    Z = compact(compact(T.swapaxes(-1, -2)).swapaxes(-1, -3)).swapaxes(-1, -3).swapaxes(-1, -2)
    if single:
        return check_tail(even_bounds(Z[:, 0], box, True), stat=stat)
    P = leg_axes(box)[2]
    return check_tail(even_bounds(Z[:, :3], box), stat=stat) and check_tail(
        leg_bounds(Z[:, 3:], P)[0][:, None], stat=stat
    )


def fused_odd_bounds(P, F, box, rounded=False):
    """Same as odd_bounds(project(...)), avoiding conversion of intermediate arrays."""
    _, _, (p, b, c), (d, f, g) = leg_axes(box)
    v = 4 * UNIT
    wd = abs(f) + abs(g)
    wx = wd * (2 * abs(d) + wd)
    params = (p, v, d * d, v * v, 2 * ROOT_DEN, 2 * ROOT + 1, b + c, wx, wd**2)
    lower, L, A = P.interval_odd(F, params) if rounded else P.centered_odd(F, params)
    G = A * (2 * d)
    return np.stack([lower + (i * b + j * c) * L + (i * f + j * g) * G for i, j in corners])[:, None]


def quadratic_odd_bounds(P, F, box):
    """A tensor of 3x3 lower controls in the two external dimensions.
    Retain total degree two in the centered p and x, then bound all cubic
    and quartic terms after substituting the square of the dimension difference.
    For each control the integer unit is independent of the D degree.
    """
    _, _, (p, b, c), (d, f, g) = leg_axes(box)
    v = 4 * UNIT
    wd = abs(f) + abs(g)
    w = max(1, b + c)
    wx = wd * (2 * abs(d) + wd)
    params = (p, v, d * d, v * v, 2 * ROOT_DEN, 2 * ROOT + 1, w, wx, wd * wd)
    A, B, C, E, G, H = P.interval_odd(F, params, quadratic=True)
    A = (A - wd**2 * (abs(G) + (4 * abs(d) * wd + wd**2) * abs(H))) * w**2
    out = []
    for i in (-1, 0, 1):
        for j in (-1, 0, 1):

            def quadratic(a, b, c, d):
                return a * c * (2 * i * i - 1) + (a * d + b * c) * i * j + b * d * (2 * j * j - 1)

            z = A + B * ((b * i + c * j) * w) + C * ((f * i + g * j) * 2 * d * w * w)
            z += E * quadratic(b, c, b, c) + G * (quadratic(b, c, f, g) * 2 * d * w)
            z += (C + H * (4 * d * d)) * (quadratic(f, g, f, g) * w * w)
            out.append(z)
    return np.stack(out)[:, None]
