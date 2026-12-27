"""Search for supporting linear inequalities on the two light OPE coefficients."""

from constrain import *
from inequalities import target, row, offsets, DIGIT
from verify import check_tile


def attempt(box, n, kind, b, **opt):
    v = target(kind, b)
    rect = [x / UNIT for x in box]
    val, lo, z, j, dt = inequalities(rect, n, [v], **opt)
    tag = "no"
    rec = None
    t = time.time()
    if min(lo, val) > 0 and z[-1] > 0:
        m, k = row(kind, b)
        scale = 1.0e36 / max(abs(z))
        y = [round(float(a * scale)) for a in z[:-1]]
        tau = round(float(scale * z[-1] / k))
        rec = [kind, n, sizes[n], box, y, b, tau]
        tag = check_tile(["m"] + rec[1:5], inequality=offsets(kind, b, tau))
    return tag, rec, [val, lo, j, round(dt, 2), round(time.time() - t, 2)]


if __name__ == "__main__":
    out, n, s, t, e, f, *targets = sys.argv[1:]
    B = ints(*map(float, [s, t, e, f]))
    for u in targets:
        a, x = u.split(",")
        b = round(float(x) * DIGIT)
        tag, rec, z = attempt(B, int(n), a, b)
        print(n, B, a, b, tag, "%.4g %.4g %d %.2fs %.2fs" % tuple(z), flush=True)
        if tag == "OK":
            with open(out, "a") as file:
                print(json.dumps(rec), file=file)
