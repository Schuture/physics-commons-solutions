from refine import *
import driver as D


def wing_tasks(records, start, end, order):
    for s, t, e, f in gaps(ints(0.5, end, 0.51, 0.53, 1.30, 1.49), records):
        s = max(s, round(start * UNIT))
        if t <= s:
            continue
        a = (s + t) / (2 * UNIT)
        pinch = 1.55 + 2.0 * (a - 0.55)
        steps = [(0.96, 9), (1.1, 9), (1.25, 9), (1.37, 11), (1.45, 13), (1.50, 13)]
        for d in [-0.033, -0.02, -0.010, 0.0, 0.010, 0.020, 0.04, 0.06, 0.1, 0.16, 0.3]:
            u = round(pinch + d, 4)
            if u > steps[-1][0]:
                steps.append((u, 15 if d < -0.026 or d > 0.04 else order))
        for x, n in steps:
            b = min(f, round(x * UNIT))
            if b > e:
                dx = round((0.0025 if n >= order else 0.005 if n == 15 else 0.01) * UNIT)
                for i in range(s, t, dx):
                    yield [i, min(i + dx, t), e, b], n
                e = b
        assert e == f


def progress(B, n, tag, meta):
    w = max(B[1] - B[0], (B[3] - B[2]) / 6) / UNIT
    if w < 0.00015:
        return []
    if tag == "no" and (w <= 0.002 or n < 15):
        if n < 15:
            n += 2
        elif n < MAX:
            n = MAX
    return [(b, n) for b in D.splitbox(B)]


if __name__ == "__main__":
    folder, njobs, lo, hi, lmax, *files = sys.argv[1:]
    MAX = int(lmax)
    args = list(wing_tasks(read(files), float(lo), float(hi), MAX))
    print("initial", args, flush=True)
    D.run(folder, int(njobs), args, progress, ns=sorted(set([9, 11, 13, 15, MAX])), func=work)
