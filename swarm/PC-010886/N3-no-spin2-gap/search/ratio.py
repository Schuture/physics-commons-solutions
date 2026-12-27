"""Probe OPE ratio sectors. Always heuristic until certified separately."""

from precision import *
from constrain import forms, inequalities


def probe(n, s, e, w=0):
    rect = [s, s + w, e, e + 8 * w]
    for a, b in [
        (0, 0),
        (1.425, 1.49),
        (1.445, 1.47),
        (1.45, 1.464),
        (1.454, 1.46),
        (1.4569, 1.45694),
    ]:
        opts = dict(bscale=7.0, step=0.0012, warm=6, weight=0.4, tol=0.002, maxit=16)
        if a:
            v, l, z, j, t = inequalities(rect, n, [forms("in", a, b)], **opts)
        else:
            ob = O.Exchange(template(n, sizes[n], 7.0, 0.0012, (1, 2)), rect)
            v, l, z, j, t = exchange(
                ob, warm=6, weight=0.4, tol=0.002, maxit=16, keep=0, threshold=1e-10
            )
        print(
            n,
            rect,
            a,
            b,
            "%.4g %.4g %d %.2fs weight %.3g" % (v, l, j, t, z[-1] / max(abs(z))),
            flush=True,
        )


if __name__ == "__main__":
    n, s, e, w = sys.argv[1:]
    probe(int(n), float(s), float(e), float(w))
