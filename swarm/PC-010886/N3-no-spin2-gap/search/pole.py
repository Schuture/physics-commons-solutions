"""Search for special mixed functionals reaching all the way to s -> 1/2."""

import oracle as O
from oracle import Template, Exchange, ld, rho, np
from fractions import Fraction as Q
from radial import moments, split_null
from seed import integerize
from verify import check_tile, UNIT
from math import isqrt
import dense, sys, time
import json

O.qp = dense.solve


class Limit(Template):
    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        U, Z = moments(0, self.H - 1, self.N, True)
        W, q, V = split_null(U, Z)

        def flint(X):
            v = X[0] * (1 << 480) + X[1] * isqrt(2 << 960)
            return np.array([str(a) for a in v.flat], ld).reshape(v.shape) * np.ldexp(ld(1), -480)

        self.S.U = flint(W)
        self.S.Z = np.array([str(a) for a in q], ld)
        z = self.S.Z @ (ld(0.5) ** np.arange(len(q)))
        self.res = flint(V)[..., 0] / z

    def data(self, s, e, combined=True):
        I, eps, sig, A, B, R, Q, W = super().data(s, e, True)
        c = self.leg((s + e) / 2)
        S = self.res @ (ld(e - s) ** (2 * np.arange(self.res.shape[-1])))
        y = (S[0] - S[1]) @ c[:, self.odd]
        z = (S[0] + S[1]) @ c * self.rsign
        sig = np.array(np.r_[np.zeros(2 * self.ne), y, z], float)
        sig /= max(np.max(abs(sig)), 1e-10)
        return I, eps, sig, A, B, R, Q, W


if __name__ == "__main__":
    n, h = map(int, sys.argv[1:3])
    g = Limit(n, h, step=0.0025)
    for a, b in [
        (0.9, 1.0),
        (1.0, 1.1),
        (1.1, 1.2),
        (1.2, 1.3),
        (1.3, 1.4),
        (1.4, 1.65),
        (0.975, 1.025),
    ]:
        box = (0.5, 0.5005, a, b)
        m = Exchange(g, box, mid=1)
        val, lo, y, j, t = O.search(m, False, keep=1e10, threshold=5e-9, scale=1, tol=0.001)
        tag = "negative"
        if min(val, lo) > 0:
            r = ["p", n, h, [round(d * UNIT) for d in box], integerize(y)]
            tag = check_tile(r)
            if tag == "OK":
                with open(sys.argv[3], "a") as f:
                    f.write(json.dumps(r) + "\n")
        print(n, a, b, val, lo, j, t, tag, flush=True)
