"""Map numerical margins on the high-s branch. No certificate."""

from precision import *
from constrain import forms, inequalities


def scan(n, s, elist, w=0, form=None):
    B = 0.35 * n + 0.35
    opts = dict(warm=5, weight=0.5, tol=0.003, maxit=16, keep=0)
    g = template(n, sizes[n], B, 0.0016, (1, 2))
    for e in elist:
        rect = [s, s + w, e, e + w * 4]
        if form is None:
            ob = O.Exchange(g, rect)
            v, l, z, j, t = exchange(ob, threshold=2e-11, **opts)
        else:
            row = forms(*form)
            v, l, z, j, t = inequalities(rect, n, [row], bscale=B, step=0.0016, **opts)
        print(
            n,
            rect,
            form,
            "%.4g %.4g %d %.2fs rel %.3g" % (v, l, j, t, z[-1] / max(abs(z))),
            flush=True,
        )


if __name__ == "__main__":
    n, s, w, elist, *form = sys.argv[1:]
    scan(
        int(n),
        float(s),
        list(map(float, elist.split(","))),
        float(w),
        [form[0]] + list(map(float, form[1:])) if form else None,
    )
