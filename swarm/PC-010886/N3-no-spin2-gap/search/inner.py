from refine import *
import driver as D


def tasks(R):
    # Regions near the short axis of the island
    tg = ints(0.5, 0.55, 0.5177, 0.51865, 1.406, 1.419)
    for B in gaps(tg, R):
        s, t, e, f = B
        for k, n in [
            (1.39, 13),
            (1.400, 13),
            (1.404, 15),
            (1.408, 15),
            (1.411, 17),
            (1.414, 17),
            (1.417, 17),
            (1.420, 17),
            (1.423, 17),
            (1.426, 17),
            (1.43, 17),
        ]:
            u = min(f, round(k * UNIT))
            if u > e:
                for a in range(s, t, 40000):
                    yield [a, min(t, a + 40000), e, u], n
                e = u
        assert e == f


def child2(B, n, tag, meta):
    w = max(B[1] - B[0], (B[3] - B[2]) / 8) / UNIT
    if n >= 17 and w < 0.00008:
        return []
    if n < 17 and (tag == "no" or w < 0.00024):
        n = 17
    return [(b, n) for b in D.splitbox(B)]


if __name__ == "__main__":
    folder, njobs, *paths = sys.argv[1:]
    init = list(tasks(read(paths)))
    print("initial", init, flush=True)
    D.run(folder, int(njobs), init, child2, ns=sorted({17} | {n for _, n in init}), func=work)
