"""Build the narrow inner frame. Points on the diagonal ridge need higher orders."""

from deep import *


def part0(R):
    for box in gaps(ints(0.5, 0.55, 0.5177, 0.51865, 1.406, 1.419), R):
        for b in subboxes(box, 5000, 37500):
            yield b, 21


def part1(R):
    tg = ints(0.5, 0.55, 0.51798, 0.51850, 1.410, 1.416)
    for B in gaps(tg, R):
        if B[0] >= 51865000:
            continue
        for b in subboxes(B, 18000, 145000):
            s, t, e, f = [x / UNIT for x in b]
            q = (s + t) / 2
            d = (e + f) / 2 - 1.41263 - (q - 0.51815) * (9.5 if q < 0.51815 else 7.6)
            if abs(d) > 0.0045:
                n = 15
            elif abs(d) > 0.0025:
                n = 17
            elif q < 0.51815:
                n = 19
            else:
                n = 21
            yield b, n


def child(B, n, tag, meta):
    w = max(B[1] - B[0], (B[3] - B[2]) / 7) / UNIT
    if w < 0.000028:
        return []
    if n < 21 and tag == "no":
        n += 2
    return [(b, n) for b in D.splitbox(B)]


if __name__ == "__main__":
    folder, cores, part, *files = sys.argv[1:]
    R = read(files)
    jobs = list((part0 if part == "0" else part1)(R))
    print("initial", jobs, flush=True)
    D.run(folder, int(cores), jobs, child, ns=[21] if part == "0" else [15, 17, 19, 21], func=high)
