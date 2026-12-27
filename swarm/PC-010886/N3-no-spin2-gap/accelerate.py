"""GMP acceleration of the integer sums, products, and polynomial tests.
The Python/NumPy version (N3_NO_GMP=1) uses full tables without compression.
Build in a temporary directory for each invocation. Never load saved binaries.
"""

import importlib.util
import os
from pathlib import Path
import subprocess
import sys
import sysconfig
import tempfile
import numpy as np


def load():
    if os.getenv("N3_NO_GMP"):
        return None
    base = Path(__file__).resolve().parent
    prefix = Path(sys.prefix)
    try:
        with tempfile.NamedTemporaryFile(prefix=".gmp-", suffix=".so", dir=base) as fp:
            fn = fp.name
            cmd = [
                "g++",
                "-O3",
                "-std=c++17",
                "-shared",
                "-fPIC",
                "-I" + sysconfig.get_path("include"),
                "-I" + str(prefix / "include"),
                str(base / "intops.cpp"),
                "-o",
                fn,
                "-L" + str(prefix / "lib"),
                "-Wl,-rpath," + str(prefix / "lib"),
                "-lgmp",
            ]
            subprocess.run(cmd, capture_output=True, check=True)
            spec = importlib.util.spec_from_file_location("_intops", fn)
            m = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(m)
            return m
    except (OSError, subprocess.CalledProcessError, ImportError):
        print("GMP unavailable, using Python integers.", file=sys.stderr)
        return None


gmp = load()


class Projection:
    def __getstate__(self):
        data = dict(self.__dict__)
        if self.mat is not None:
            data["mat"] = gmp.pack(self.mat)
        if "rounded" in data:
            mat, *info = self.rounded
            data["rounded"] = (gmp.pack(mat), *info)
        return data

    def __setstate__(self, data):
        if data["mat"] is not None:
            data["mat"] = gmp.unpack(*data["mat"])
        if "rounded" in data:
            mat, *info = data["rounded"]
            data["rounded"] = (gmp.unpack(*mat), *info)
        self.__dict__.update(data)

    @classmethod
    def build(cls, S, den, N, origin, mixed):
        result = cls.__new__(cls)
        result.shape = (2, len(S) if mixed else 1, len(den) + N)
        rows = []
        A, B = 1, 0
        for terms in S:
            rows.append((A, B, [(j, np.ascontiguousarray(X)) for j, X in terms.items()]))
            A, B = 3 * A - 4 * B, 3 * B - 2 * A
        result.mat = gmp.build(rows, N, len(den), mixed, origin, 1)
        return result

    def __init__(self, U, origin=0):
        # Z[sqrt,x,D,parity,monomial]
        p, q, r, x, d = U.shape
        self.shape = (p, x, d)
        self.mat = gmp.prepare(
            np.ascontiguousarray(U.transpose(0, 3, 4, 1, 2).reshape(p * x * d, q * r)),
            d if origin else 0,
            origin,
            1,
        )

    def __call__(self, F, mixed):
        if mixed:
            A, B, Q, R, C = F
            W = np.vstack([C + Q, C - Q])
        elif len(F) == 1:
            W = F[0]
        else:
            W = np.hstack([F[0], F[1], F[3]])
        V = gmp.product(self.mat, np.ascontiguousarray(W))
        V = np.array(V, dtype=object).reshape(*self.shape, -1)
        if mixed:
            return V
        if len(F) == 1:
            return V[:, 0]
        return V[:, 0].reshape(V.shape[0], V.shape[2], 3, -1).swapaxes(1, 2)

    def centered_odd(self, F, params):
        _, _, Q, R, C = F
        W = np.vstack([C + Q, C - Q])
        y = gmp.product(self.mat, np.ascontiguousarray(W), (self.shape[1], *params))
        return np.array(y, dtype=object).reshape(3, self.shape[2])

    def compress(self, N, root0, root1, bits=144, sides=2):
        """Additional interval path with a 16-adic change of monomial units."""
        from radial import indices

        shift = [4 * (N - u - 2 * b) for u, b in indices(N)] * sides
        cap, used, meta = gmp.compress(self.mat, self.shape[2], root0, root1, bits, shift)
        scale, radius = np.array(meta, dtype=object).reshape(2, self.shape[2])
        self.rounded = cap, used, scale, radius, bits, N

    def interval_even(self, F, box, quadratic=False):
        """Affine or quadratic bounds for even legs from rounded products.
        All entries in a matrix must use a common positive scale.
        """
        from domains import corners
        from radial import require

        cap, used, scale, radius, bits, N = self.rounded
        require(used == 1 and self.shape[1] == 1)
        M, P, A, B, width, axes = shorten_even(F, N, box)
        y = gmp.product(cap, M)
        Z = np.array(y, object).reshape(self.shape[2], len(axes), -1)
        Z *= scale[:, None, None] * P
        # Truncation of the table, truncation of the shifted legs, then
        # the higher powers of the centered variables, each of magnitude <=1.
        loss = radius[:, None] * A + scale[:, None] * ((1 << bits) * B)
        points = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)] if quadratic else corners
        mult = np.array([[i * b + j * c for a, b, c in axes] for i, j in points], object)
        center = width * Z[None, :, :, 0] + Z[None, :, :, 1] * mult[:, None, :]
        if quadratic:
            center *= width
            if Z.shape[2] >= 3:
                square = np.array(
                    [
                        [
                            b * b * (2 * i * i - 1) + 2 * b * c * i * j + c * c * (2 * j * j - 1)
                            for a, b, c in axes
                        ]
                        for i, j in points
                    ],
                    object,
                )
                center += Z[None, :, :, 2] * square[:, None, :]
            loss += abs(Z[:, :, 3:]).sum(axis=-1)
            loss *= width**2
        else:
            loss += abs(Z[:, :, 2:]).sum(axis=-1)
            loss *= width
        lower = center - loss
        if len(axes) == 1:
            return lower.swapaxes(1, 2)
        upper = center[:, :, 2] + loss[:, 2]
        return np.concatenate([lower.swapaxes(1, 2), upper[:, None, :]], axis=1)

    def lower_isolated(self, F, box):
        """Lower polynomial on the box for odd scalar exchange at D=s.
        Only x,p,s >= 0 are used for the final downward rounding.
        """
        from radial import indices, require
        from domains import UNIT
        from weights import ROOT_DEN

        cap, used, scale, radius, _, N = self.rounded
        s, t, e, f = box
        require(0 <= s <= t < e <= f)
        _, _, Q, _, C = F
        W = np.vstack([C + Q, C - Q])
        mult = np.array([16 ** (u + 2 * b) for u, b in indices(N)] * 2, object)
        W = np.ascontiguousarray(W * mult[:, None])
        # Upper bound for sum_kj |W_kj| p^j by Horner with ceilings.
        T = 0
        for c in abs(W).sum(axis=0)[::-1]:
            T = c + (T * (t + f) + 2 * UNIT - 1) // (2 * UNIT)
        # Upper bound for 1+x+...+x^K.
        A = 1
        for _ in range(1, self.shape[1]):
            A = 1 + (A * (f - s) ** 2 + UNIT**2 - 1) // UNIT**2
        y = gmp.product(cap, W)
        Z = np.array(y, object).reshape(used, self.shape[2], -1)
        Z *= scale[None, :, None]
        Z[0, :, 0] -= radius * (A * T)
        Z //= 2 * ROOT_DEN * 16**N
        # Retain enough nominal degree for the common light matrix.
        if used < N // 2 + 1:
            T = np.zeros((N // 2 + 1, *Z.shape[1:]), dtype=object)
            T[:used] = Z
            Z = T
        return np.stack([Z, np.zeros_like(Z)])

    def interval_odd(self, F, params, quadratic=False):
        cap, used, scale, radius, bits, N = self.rounded
        p, v, x, vv, _, _, wp, wx, wd2 = params
        wp = max(wp, 1)
        W, S, total, discarded = shorten_weight(F, N, p, v, wp)
        # W is already written in terms of t=(vp_actual-p)/wp.
        args = (used, 0, 1, x, vv, None, None, 1, wx, wd2, quadratic)
        y = gmp.product(cap, W, args)
        Z = np.array(y, dtype=object).reshape(6 if quadratic else 3, self.shape[2]) * (S * scale)
        # Bound the geometric sum without rounding its base up to an integer.
        A = 1
        for _ in range(1, self.shape[1]):
            A = 1 + (A * (abs(x) + wx) + vv - 1) // vv
        # UU.VV - M.V = (UU-M).VV + M.(VV-V).
        loss = radius * total + scale * ((1 << bits) * discarded)
        Z[0] -= loss * (A * vv ** (used - 1))
        if quadratic:
            return Z
        Z[0] *= wp
        Z[2] *= wp
        return Z


_previous = None
_weights = {}


def shorten_weight(F, N, p, v, wp):
    """Exact leg substitution, then charge the sum of all discarded bits."""
    global _previous
    from radial import indices
    from weights import affine

    if _previous is not F:
        _previous = F
        _weights.clear()
    key = N, p, v, wp
    if key in _weights:
        return _weights[key]
    _, _, Q, R, C = F
    W = np.vstack([C + Q, C - Q])
    mult = np.array([1 << (4 * (u + 2 * b)) for u, b in indices(N)] * 2, object)
    W = affine(W, p, wp, v) * mult[:, None]
    total = abs(W).sum()
    S = 1 << max(0, max(abs(W).flat).bit_length() - 144)
    V = np.sign(W) * (abs(W) // S)
    discarded = abs(W - S * V).sum()
    nz = np.flatnonzero(abs(V).sum(axis=0))
    used = max(2, nz[-1] + 1) if len(nz) else 2
    out = np.ascontiguousarray(V[:, :used]), S, total, discarded
    _weights[key] = out
    return out


_even_previous = None
_even_cache = {}


def shorten_even(F, N, box):
    """As in shorten_weight, using the same width and divisor for all legs."""
    global _even_previous
    from domains import UNIT, leg_axes
    from weights import affine
    from radial import indices

    if _even_previous is not F:
        _even_previous = F
        _even_cache.clear()
    key = N, tuple(box)
    if key in _even_cache:
        return _even_cache[key]
    legs = [F[0]] if len(F) == 1 else [F[0], F[1], F[3]]
    axes = leg_axes(box)[: len(legs)]
    width = max(1, max(abs(b) + abs(c) for a, b, c in axes))
    mult = np.array([16 ** (u + 2 * b) for u, b in indices(N)], object)
    W = np.stack([affine(f, a, width, 4 * UNIT) for f, (a, b, c) in zip(legs, axes)], axis=1)
    W *= mult[:, None, None]
    P = 1 << max(0, max(abs(W).flat).bit_length() - 144)
    M = np.sign(W) * (abs(W) // P)
    A = abs(W).sum(axis=(0, 2))
    B = abs(W - P * M).sum(axis=(0, 2))
    nz = np.flatnonzero(abs(M).sum(axis=(0, 1)))
    length = max(2, nz[-1] + 1) if len(nz) else 2
    V = np.ascontiguousarray(M[:, :, :length]).reshape(W.shape[0], -1)
    out = V, P, A, B, width, axes
    _even_cache[key] = out
    return out
