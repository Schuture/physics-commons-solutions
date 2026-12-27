"""Use two prior OPE witnesses when asking to exclude a box."""

from precision import *
from constrain import forms, inequalities
import inequalities as IQ


def sector_witness(box, n, low=1425000, high=1490000, **opts):
    rect = [x / UNIT for x in box]
    rows = [forms("in", low / IQ.DIGIT, high / IQ.DIGIT)]
    val, lo, z, j, dt = inequalities(rect, n, rows, **opts)
    tag = "no"
    rec = None
    t = time.time()
    if min(lo, val) > 0 and z[-1] > 0:
        den = IQ.sector(low, high)[1]
        scale = 1.0e36 / max(abs(z))
        y = [round(float(a * scale)) for a in z[:-1]]
        tau = round(float(scale * z[-1] / den))
        if tau > 0:
            rec = ["c", n, sizes[n], box, y, low, high, tau]
            tag = check_tile(["m"] + rec[1:5], inequality=IQ.sector_offsets(low, high, tau))
    return tag, rec, [val, lo, j, round(dt, 2), round(time.time() - t, 2)]


def conditional(task):
    box, n = task
    try:
        return sector_witness(
            box, n, bscale=7.0, step=0.00085, warm=6, weight=0.4, tol=0.002, maxit=20, keep=0
        )
    except Exception:
        return "error", None, [traceback.format_exc()]


def jobs(n):
    for box in [
        (0.5183, 0.5184, 1.4135, 1.4143),
        (0.5184, 0.5185, 1.4143, 1.4151),
        (0.5185, 0.51865, 1.4151, 1.4163),
        (0.5182, 0.51825, 1.4130, 1.4134),
        (0.51816, 0.5182, 1.4127, 1.4130),
        (0.51812, 0.51815, 1.4123, 1.4126),
        (0.5181, 0.51812, 1.4121, 1.4123),
        (0.51805, 0.5181, 1.4115, 1.4121),
        (0.518, 0.51805, 1.411, 1.4115),
        (0.51825, 0.5183, 1.4134, 1.4138),
        (0.5183, 0.51835, 1.41365, 1.41405),
        (0.5183, 0.51832, 1.41375, 1.41391),
    ]:
        yield ints(*box), n


if __name__ == "__main__":
    folder, cores, n = sys.argv[1:]
    D.run(folder, int(cores), list(jobs(int(n))), no_more, ns=[int(n)], func=conditional)
