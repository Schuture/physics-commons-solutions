"""Generate refinements near the island."""

from refine import *
import driver as D


def children(B, n, tag, meta):
    w = max(B[1] - B[0], (B[3] - B[2]) / 8) / UNIT
    if w < 0.00015 and n >= 15:
        return []
    if n <= 11 and w <= 0.003:
        n = 13
    if n <= 13 and w <= 0.0015:
        n = 15
    return [(b, n) for b in D.splitbox(B)]


def init_tasks(R):
    tg = ints(0.5, 0.55, 0.517, 0.52, 1.402, 1.428)
    for s, t, e, f in gaps(tg, R):
        top = e
        for k, n in [
            (1.35, 11),
            (1.38, 11),
            (1.4, 13),
            (1.415, 13),
            (1.43, 15),
            (1.45, 15),
            (1.47, 15),
            (1.49, 15),
        ]:
            u = min(f, round(k * UNIT))
            if u > top:
                yield [s, t, top, u], n
                top = u
        assert top == f


if __name__ == "__main__":
    args = list(init_tasks(read([sys.argv[3]])))
    D.run(sys.argv[1], int(sys.argv[2]), args, children, ns=[11, 13, 15], func=work)
