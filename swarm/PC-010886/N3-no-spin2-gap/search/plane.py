"""Try to certify an oblique bound a*s+b*e<t/UNIT by subtracting a positive
multiple of the affine target from the identity, on one full rectangle.
Controls and the finite sampling here are only for search.
"""

from bezier import *
import math


def seek(
    B,
    n,
    sector,
    a,
    b,
    t,
    zone="core",
    degree=10,
    step=0.00058,
    cycles=19,
    terms=3,
    idscale=0.25,
    lightscale=0.6,
    verbose=False,
    verify=False,
    **opt,
):
    g = model(n, tune(n), zone, step, degree)
    start = time.time()
    base = O.Exchange(g, [v / UNIT for v in B])
    lo, hi = sector
    aug = Augment(base, [forms("in", lo / IQ.DIGIT, hi / IQ.DIGIT), [0.0, 0.0, 0.0, 0.0]])
    convert(aug, terms, idscale, lightscale)
    # Exact affine polynomial has these Bernstein control values.
    x, y, h, k = B
    scale0 = max(abs(a * (y - x)), abs(b * (k - h)), 1)
    for r, (i, j) in enumerate(product(range(terms + 1), repeat=2)):
        v = a * (x * (terms - i) + y * i) + b * (h * (terms - j) + k * j) - t * terms
        aug.c0[r, 1] = -idscale * v / (terms * scale0)
    opts = dict(
        global_only=True,
        maxit=cycles,
        tol=0.002,
        keep=0.0002,
        expand=1,
        threshold=3.0e-14,
        complete=0,
    )
    opts.update(opt)
    v, l, z, j, dt = prune(aug, verbose, **opts)
    tag = "no"
    rec = None
    check = time.time()
    if min(v, l, min(z[-2:])) > 0:
        w = fixed(z)
        denom = IQ.sector(lo, hi)[1]
        V = norm(np.r_[fixed(g.P0) @ w[:-2], w[-2:] * scale])
        if V[-2] >= denom and V[-1] >= scale0:
            rec = ["a", n, height(n), B, V[:-2], lo, hi, V[-2] // denom, a, b, t, V[-1] // scale0]
            if verify:
                import facets

                tag = facets.check_one(rec)
            else:
                tag = "nominal"
    return tag, rec, [v, l, j, round(check - start, 2), round(time.time() - check, 2)]


def probe(n, zone, args, planes):
    s, t, e, f, lo, hi = args
    B = ints(s, t, e, f)
    sec = round(lo * IQ.DIGIT), round(hi * IQ.DIGIT)
    for item in planes:
        i, j, v = map(int, item.split(","))
        print("start", item, flush=True)
        tag, r, meta = seek(B, n, sec, i, j, v, zone=zone, verbose=True)
        print("trial", n, B, i, j, v, tag, meta, flush=True)


if __name__ == "__main__":
    n, zone, *params = sys.argv[1:]
    probe(int(n), zone, list(map(float, params[:6])), params[6:])
